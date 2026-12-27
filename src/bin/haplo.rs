//! haplo (Haplosaurus): see vep_rs::haplo.
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let Err(e) = vep_rs::haplo::cli(&args) {
        let e = e.trim_end();
        if e.starts_with("ERROR") && !e.contains('\n') && !e.starts_with("ERROR: Failed") {
            eprintln!("{e}");
        } else if e.contains("Failed to parse command-line flags") {
            eprintln!("{e}");
        } else {
            eprintln!("\n-------------------- EXCEPTION --------------------\nMSG: {e}\n---------------------------------------------------");
        }
        std::process::exit(255);
    }
}
