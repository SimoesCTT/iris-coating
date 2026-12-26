use iris_core::*;
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("help");
    let num = |i: usize, d: f64| args.get(i).and_then(|v| v.parse().ok()).unwrap_or(d);
    match cmd {
        "presets" => { for (i, n) in PRESET_NAMES.iter().enumerate() { println!("{i}  {n}"); } }
        "analyze" => print!("{}", report(num(2, 1.0) as usize, num(3, 550.0), num(4, 0.0))),
        "csv" => {
            let (_, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            println!("wavelength_nm,R_pct,T_pct,A_pct");
            for (w, v) in spectrum(&s, 350.0, 900.0, 111, num(4, 0.0)) {
                println!("{w:.0},{:.4},{:.4},{:.4}", v.r * 100.0, v.t * 100.0, v.a * 100.0);
            }
        }
        "refine" => {
            let (name, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            let (out, before, after) = refine(&s, 420.0, 680.0, num(4, 0.0));
            println!("{name}\nBand avg R: {:.4}% -> {:.4}%\n{}", before * 100.0, after * 100.0, stack_table(&out));
        }
        "yield" => {
            let (name, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            let (y, nom) = monte_carlo_yield(&s, 420.0, 680.0, 0.0, num(4, 1.0), 2.0, 200, 42);
            println!("{name}\nNominal band avg R = {:.4}%\nMonte Carlo yield (1% sigma, spec 2x nominal): {:.1}% of 200 runs", nom * 100.0, y * 100.0);
        }
        "version" => println!("{}", version()),
        _ => println!("Iris - thin-film optical coating designer\nUsage:\n  iris presets\n  iris analyze [preset] [design_nm] [angle_deg]\n  iris csv [preset] [design_nm] [angle_deg]\n  iris refine [preset] [design_nm] [angle_deg]\n  iris yield [preset] [design_nm] [sigma_pct]\nDesktop GUI and Android app included in the Iris download. US$29, no refunds. Support amexsimoes@gmail.com"),
    }
}
