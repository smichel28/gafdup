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

use clap::Parser;
use std::process::ExitCode;

/// Mark and remove PCR/optical duplicates from a GAF file produced by vg giraffe.
///
/// Two copies are duplicates when they start at the same 5' position on the graph
/// (first node, orientation, offset corrected for leading insertions).
/// For each group, the copy with the highest alignment score (AS) is kept.
#[derive(Parser)]
#[command(version, about)]
struct Args {
    /// Input GAF file from vg giraffe (can be gzipped)
    #[arg(short, long)]
    input: String,

    /// Output GAF file without duplicates
    #[arg(short, long)]
    output: String,

    /// Do not mark as duplicates fragments (pairs with one unmapped mate) that start at the
    /// same position as a mate of a properly mapped pair
    #[arg(long)]
    no_fragment_vs_pair: bool,
}

fn main() -> ExitCode {
    let args = Args::parse();

    if args.input == args.output {
        eprintln!("error: input and output must be different files");
        return ExitCode::FAILURE;
    }

    match gafdup::gafdup(&args.input, &args.output, !args.no_fragment_vs_pair) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}