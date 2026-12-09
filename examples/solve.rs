//! Solve a network file and print every table as CSV.
//!
//! `cargo run --example solve -- network.json` (pipegrid or pandapipes JSON)

use pipegrid::Network;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("usage: solve <network.json>")?;
    let text = std::fs::read_to_string(&path)?;
    let net = if text.get(..4096.min(text.len())).is_some_and(|head| head.contains("\"pandapipesNet\"")) {
        Network::from_pandapipes_json(&text)?
    } else {
        Network::from_json(&text)?
    };
    let solution = net.solve()?;
    for table in solution.tables() {
        println!("# {}\n{}", table.name, table.to_csv());
    }
    Ok(())
}
