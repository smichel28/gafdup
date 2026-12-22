/*
Copyright (C) 2026 Samuel Michel
This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
*/

use std::collections::{HashMap, hash_map::Entry};
use std::hash::Hash;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, BufRead, Write};
use flate2::read::MultiGzDecoder;

/* For reading and writing files */

pub fn read_file(file_path: &str) -> io::Result<Box<dyn BufRead>> {
    let file = File::open(file_path)?;
    if file_path.ends_with(".gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

pub fn write_file(file_path: &str) -> io::Result<BufWriter<File>> {
    let file = File::create(file_path)?;
    Ok(BufWriter::new(file))
}


fn leading_insertion_in_cs(cs_field: &str) -> usize {
    match cs_field.strip_prefix('+') {
        Some(rest) => rest.find([':', '*', '+', '-', '~']).unwrap_or(rest.len()),
        None => 0,
    }
}

// 5' position of a mate mapped to a graph
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct MateKey {
    // the node id and orientation are jointly saved into one unsigned integer
    // of 32 bits: the first bit (on the right) contains the orientation, and the 31
    // other bits are used to save the node id, which must therefore be smaller than 
    // or equal to 2^31 - 1
    pub node_strand: u32, // (first node it touches << 1) | orientation of the node (1 = forward)

    pub pos: i32,  // 5' position (taking into account insertions at the start of the read)
}

// one bit of the u32 is used for the orientation of the node
const MAX_NODE_ID: u32 = u32::MAX >> 1;   // 2^31 - 1

// Info of a gaf line
#[derive(Debug)]
pub struct GafLine {
    pub key: MateKey,
    pub score: Option<i32>, // alignment score
    pub mate: Option<(bool, String)>, // (true = first mate, name of mate), None if no mate
}

pub fn parse_gaf_line(line: String) -> Option<GafLine> {

    if line.starts_with('@') { return None; } // GAF header lines

    let mut line_it = line.split('\t');

    // strand
    let strand_positive: bool = line_it.nth(4).expect("Missing column 5") == "+";

    if !strand_positive {return None;} // only accept vg giraffe output

    // nodes where the read maps
    let path = line_it.next().expect("Missing column 6");

    if path == "*" {return None;} // read hasn't mapped
            
    // direction on the first node
    let forward: bool = path.starts_with(">");
    
    // first node id
    let end_of_first_node_in_path = path[1..].find(['>', '<'])
        .map_or(path.len(), |i| i + 1);
    let first_node: u32 = path[1..end_of_first_node_in_path].parse().unwrap();

    // checks that the node id <= 2^31 - 1
    assert!(first_node <= MAX_NODE_ID, "node id {first_node} >= 2^31 is not supported");

    // position in the first node
    let start_pos_in_path: i32 = line_it.nth(1).expect("Missing column 8").parse().unwrap();

    let mut read_quality: Option<i32> = None;
    let mut size_of_leading_insertion: Option<i32> = None;
    let mut mate: Option<(bool, String)> = None; // (true = first mate, name of mate)
    for elem in line_it.skip(4) {
        if let Some(cs) = elem.strip_prefix("cs:Z:") {
            size_of_leading_insertion = Some(leading_insertion_in_cs(cs) as i32);
        } else if let Some(score) = elem.strip_prefix("AS:i:") {
            read_quality = Some(score.parse().unwrap());
        } else if let Some(next) = elem.strip_prefix("fn:Z:") {
            mate = Some((true, next.to_string()));
        } else if let Some(prev) = elem.strip_prefix("fp:Z:") {
            mate = Some((false, prev.to_string()));
        }
    }

    let size_of_leading_insertion = size_of_leading_insertion.expect(
        "no cs tag in GAF line: cannot compute the 5' position of the read. \
        Is this GAF produced by vg giraffe?");

    Some(GafLine{
        key: MateKey{node_strand: (first_node << 1) | forward as u32, pos: start_pos_in_path - size_of_leading_insertion},
        score: read_quality,
        mate})
}

type Best = (i32, u32, u32);

fn add_copy<K: Hash + Eq>(map: &mut HashMap<K, Best>, 
                          key: K, 
                          score: i32, 
                          lines: (u32, u32),
                          dup: &mut [bool], 
                          n: &mut u32, 
                          n_dup: &mut u32) {
    *n += 1;
    match map.entry(key) {
        Entry::Vacant(e) => { // never seen this read before
            e.insert((score, lines.0, lines.1)); 
        }
        Entry::Occupied(mut e) => { // previously seen
            *n_dup += 1;
            let best = e.get_mut();
            if score > best.0 {
                // the new read has a higher score -> we replace with this new and set the previous one as a duplicate
                dup[best.1 as usize] = true;
                dup[best.2 as usize] = true;
                *best = (score, lines.0, lines.1);
            } else {
                // the new read has a lower or equal score -> it is set as a duplicate
                dup[lines.0 as usize] = true;
                dup[lines.1 as usize] = true;
            }
        }
    }
}

pub struct DupStats {pub pairs: f64, pub dup_pairs: f64, pub frags: f64, pub dup_frags: f64}

pub fn find_duplicated_reads(gaf_file: &str, compare_fragments_and_pairs: bool) -> io::Result<(Vec<bool>, DupStats)> {

    let gaf_file_lines = read_file(gaf_file)?.lines();

    let mut lines_duplicated: Vec<bool> = Vec::new();
    let mut pending: Option<(u32, GafLine)> = None;
    let mut pairs: HashMap<(MateKey, MateKey), Best> = HashMap::new();
    let mut fragments: HashMap<MateKey, Best> = HashMap::new();

    let mut n_pairs: u32 = 0;
    let mut n_dup_pairs: u32 = 0;
    let mut n_frags: u32 = 0;
    let mut n_dup_frags: u32 = 0;

    for (line_num, gaf_line) in gaf_file_lines.enumerate() {

        let line_num = u32::try_from(line_num).expect("GAF file has more than 4 billion lines");
        lines_duplicated.push(false);

        let Some(r) = parse_gaf_line(gaf_line?) else {continue};
        
        let score = r.score.unwrap_or(0);

        match r.mate.as_ref().map(|m| m.0) {

            // first mate
            Some(true) => {
                if let Some((l, orphan)) = pending.replace((line_num, r)) {
                    let s = orphan.score.unwrap_or(0);
                    add_copy(&mut fragments, orphan.key, s, (l,l), &mut lines_duplicated, &mut n_frags, &mut n_dup_frags);
                }
            },
            
            // second mate
            Some(false) => {
                if let Some((l, first_mate)) = pending.take() { 
                    // some gaf line is pending
                    
                    let mate_of_current_line = r.mate.as_ref().map(|m| &m.1);
                    
                    if first_mate.mate.as_ref().map(|m| &m.1) == mate_of_current_line { 
                        // the pending line is the mate of the current line
                        
                        let s = first_mate.score.unwrap_or(0) + score;
                        let key = (first_mate.key.min(r.key), first_mate.key.max(r.key));
                        add_copy(&mut pairs, key, s, (l,line_num), &mut lines_duplicated, &mut n_pairs, &mut n_dup_pairs);

                    } else {

                        let s = first_mate.score.unwrap_or(0);
                        add_copy(&mut fragments, first_mate.key, s, (l, l), &mut lines_duplicated, &mut n_frags, &mut n_dup_frags);
                        add_copy(&mut fragments, r.key, score, (line_num, line_num), &mut lines_duplicated, &mut n_frags, &mut n_dup_frags);
                        
                    }

                } else {

                    add_copy(&mut fragments, r.key, score, (line_num, line_num), &mut lines_duplicated, &mut n_frags, &mut n_dup_frags);

                }
            }
            
            // if there is no mate for this line
            None => add_copy(&mut fragments, r.key, score, (line_num, line_num), &mut lines_duplicated, &mut n_frags, &mut n_dup_frags),

        }

    } 

    // if a pending line remains
    if let Some((l, orphan)) = pending.take() {
        let s = orphan.score.unwrap_or(0);
        add_copy(&mut fragments, orphan.key, s, (l, l), &mut lines_duplicated, &mut n_frags, &mut n_dup_frags);
    }

    if compare_fragments_and_pairs {
        // each fragment key will be compared to the keys of the different mate pairs

        for (k1,k2) in pairs.keys() {
            for k in [k1, k2] {
                if let Some((_, l, _)) = fragments.remove(k) {
                    lines_duplicated[l as usize] = true;
                    n_dup_frags += 1;
                }
            }
        }
    }

    Ok((lines_duplicated, DupStats{pairs:n_pairs as f64, dup_pairs: n_dup_pairs as f64, frags: n_frags as f64, dup_frags: n_dup_frags as f64}))

}

pub fn write_gaf_without_duplicated_reads(gaf_file: &str, new_gaf_file: &str, lines_duplicated: Vec<bool>) -> io::Result<()> {

    let gaf_file_lines = read_file(gaf_file)?.lines();
    let mut new_gaf_output = write_file(new_gaf_file)?;

    for (gaf_line, is_dup) in gaf_file_lines.zip(lines_duplicated) {
        if is_dup {continue;}
        writeln!(new_gaf_output, "{}", gaf_line?)?;
    }

    new_gaf_output.flush()?;

    Ok(())
}

pub fn print_stats(stats: DupStats) {
    let prop_dup_tot = (2.0 * stats.dup_pairs + stats.dup_frags) / (2.0 * stats.pairs + stats.frags);
    let prop_dup_pairs = stats.dup_pairs/stats.pairs;
    let prop_dup_frags = stats.dup_frags/stats.frags;
    let ntot = 2.0*stats.pairs+stats.frags;

    eprintln!("prop_dup_tot,prop_dup_pairs,prop_dup_frags,n_reads,n_pairs,n_frags");
    eprintln!("{prop_dup_tot},{prop_dup_pairs},{prop_dup_frags},{},{},{}",ntot, stats.pairs, stats.frags)
}

pub fn gafdup(gaf_file: &str, new_gaf_file: &str, compare_fragments_and_pairs: bool) -> io::Result<()> {
    
    let (lines_duplicated, stats) = find_duplicated_reads(gaf_file, compare_fragments_and_pairs)?;

    write_gaf_without_duplicated_reads(gaf_file, new_gaf_file, lines_duplicated)?;

    print_stats(stats);

    Ok(())
}