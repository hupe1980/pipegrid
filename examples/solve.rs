//! Solve a network file and print every table as CSV.
//!
//! `cargo run --example solve -- network.json` (pipegrid or pandapipes JSON)

use pipegrid::Network;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("usage: solve <network.json>")?;
    let text = std::fs::read_to_string(&path)?;
    let solution = Network::from_json(&text)?.solve()?;
    for table in solution.tables() {
        println!("# {}\n{}", table.name, table.to_csv());
    }
    Ok(())
}
