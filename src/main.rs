use iris_core::*;
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(|s| s.as_str()).unwrap_or("help");
    let num = |i: usize, d: f64| args.get(i).and_then(|v| v.parse().ok()).unwrap_or(d);
    match cmd {
        "presets" => { for (i, n) in PRESET_NAMES.iter().enumerate() { println!("{i}  {n}"); } }
        "materials" => {
            println!("material,n_550,k_550,n_400,n_700,source_550");
            for m in ALL_MATERIALS {
                let a = m.index(550.0);
                println!("{},{:.4},{:.4},{:.4},{:.4},{}", m.name(), a.re, a.im,
                    m.index(400.0).re, m.index(700.0).re, m.source_line(550.0));
            }
        }
        "analyze" => print!("{}", report(num(2, 1.0) as usize, num(3, 550.0), num(4, 0.0))),
        "csv" => {
            let (_, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            println!("wavelength_nm,R_pct,T_pct,A_pct,Rs_pct,Rp_pct");
            for (w, v) in spectrum(&s, 350.0, 900.0, 111, num(4, 0.0)) {
                let rs = rt_pol_pub(&s, w, num(4, 0.0), Pol::S).r;
                let rp = rt_pol_pub(&s, w, num(4, 0.0), Pol::P).r;
                println!("{w:.0},{:.4},{:.4},{:.4},{:.4},{:.4}", v.r*100.0, v.t*100.0, v.a*100.0, rs*100.0, rp*100.0);
            }
        }
        "refine" => {
            let (name, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            let (out, before, after) = refine(&s, 420.0, 680.0, num(4, 0.0));
            println!("{name}\nBand avg R: {:.4}% -> {:.4}%\n{}", before*100.0, after*100.0, stack_table(&out));
        }
        "target" => { // iris target preset from to want_r(1/0) value_pct
            let (name, s) = preset(num(2, 1.0) as usize, 550.0);
            let tg = Target::band(num(3,420.0), num(4,680.0), 41, num(5,1.0)>0.5, num(6,0.0)/100.0);
            let (out, b, a) = refine_target(&s, &tg);
            println!("{name}\nTarget RMS merit: {:.4}% -> {:.4}%\n{}", b*100.0, a*100.0, stack_table(&out));
        }
        "evolve" => {
            let (name, s) = preset(num(2, 1.0) as usize, 550.0);
            let tg = Target::band(num(3,420.0), num(4,680.0), 41, num(5,1.0)>0.5, num(6,0.0)/100.0);
            let (out, b, a) = evolve_target(&s, &tg, 42, 250);
            println!("{name}\nDE+NM target RMS merit: {:.4}% -> {:.4}%\n{}", b*100.0, a*100.0, stack_table(&out));
        }
        "needle" => { // synthesize AR from bare BK7 (or preset seed)
            let seed = if args.get(2).is_some() { preset(num(2,7.0) as usize, 550.0).1 }
                else { preset(7, 550.0).1 };
            let tg = Target::band(num(3,420.0), num(4,680.0), 41, true, 0.0);
            let (out, b, a) = needle_synthesize(&seed, &tg,
                &[Material::Ta2O5, Material::SiO2, Material::MgF2, Material::Al2O3],
                num(5,10.0) as usize);
            println!("Needle synthesis\nTarget RMS merit: {:.4}% -> {:.4}%\n{}", b*100.0, a*100.0, stack_table(&out));
            print!("{}", export_design(&out));
        }
        "ellips" => {
            let (name, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            println!("{name}\nwavelength_nm,Psi_deg,Delta_deg,phase_deg,group_delay_fs");
            for i in 0..=20 { let w = 350.0 + 27.5*i as f64;
                let (psi, d) = ellipsometry(&s, w, num(4,70.0));
                let (ph, gd) = phase_group_delay(&s, w, num(4,70.0), Pol::P);
                println!("{w:.0},{psi:.3},{d:.3},{ph:.3},{gd:.3}");
            }
        }
        "angle" => {
            let (_, s) = preset(num(2, 2.0) as usize, num(3, 550.0));
            let angles: Vec<f64> = (0..=8).map(|i| i as f64*10.0).collect();
            println!("wavelength_nm,{}", angles.iter().map(|a| format!("R_{a:.0}deg_pct")).collect::<Vec<_>>().join(","));
            for (i, row) in angle_map(&s, 350.0, 900.0, 56, &angles).iter().enumerate() {
                println!("{:.0},{}", 350.0+10.0*i as f64,
                    row.iter().map(|r| format!("{:.3}", r*100.0)).collect::<Vec<_>>().join(","));
            }
        }
        "sensitivity" => {
            let (name, s) = preset(num(2, 1.0) as usize, 550.0);
            let tg = Target::band(420.0, 680.0, 27, true, 0.0);
            println!("{name}\nlayer,material,thickness_nm,dMerit_per_nm_pct");
            for (i, d) in sensitivities(&s, &tg).iter().enumerate() {
                println!("{},{},{:.2},{:.5}", i+1, s.layers[i].material.name(), s.layers[i].thickness_nm, d*100.0);
            }
        }
        "bothfaces" => {
            let (name, s) = preset(num(2, 0.0) as usize, num(3, 550.0));
            let v = rt_both_faces(&s, &s.layers.clone(), num(3,550.0), num(4,0.0));
            println!("{name} on both faces (incoherent substrate)\nR = {:.3}%  T = {:.3}%  A = {:.3}%",
                v.r*100.0, v.t*100.0, v.a*100.0);
        }
        "export" => {
            let (_, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            match args.get(4).map(|x| x.as_str()) {
                Some("json") => println!("{}", export_json(&s)),
                Some("zemax") => print!("{}", export_zemax_table(&s)),
                _ => print!("{}", export_design(&s)),
            }
        }
        "yield" => {
            let (name, s) = preset(num(2, 1.0) as usize, num(3, 550.0));
            let (y, nom) = monte_carlo_yield(&s, 420.0, 680.0, 0.0, num(4, 1.0), 2.0, 200, 42);
            println!("{name}\nNominal band avg R = {:.4}%\nMonte Carlo yield (sigma {}%, spec 2x nominal): {:.1}% of 200 runs",
                nom*100.0, num(4,1.0), y*100.0);
        }
        "dls" => {
            let (name, s) = preset(num(2, 0.0) as usize, 550.0);
            let tg = Target::band(num(3,420.0), num(4,680.0), 41, num(5,1.0)>0.5, num(6,0.0)/100.0);
            let (out, b, a) = dls_refine_target(&s, &tg, 60);
            println!("{name}\nDLS target RMS merit: {:.4}% -> {:.4}%\n{}", b*100.0, a*100.0, stack_table(&out));
        }
        "fit" => { // iris fit preset measured.csv
            let (name, s) = preset(num(2, 0.0) as usize, 550.0);
            let path = args.get(3).map(|x| x.as_str()).unwrap_or("");
            match std::fs::read_to_string(path) {
                Ok(csv) => { let (out,b,a,n) = fit_measured(&s,&csv);
                    println!("{name}\nMeasured fit ({n} points) RMS: {:.4}% -> {:.4}%\n{}", b*100.0,a*100.0,stack_table(&out)); }
                Err(e) => println!("cannot read {path}: {e}"),
            }
        }
        "tolerance" => { // iris tolerance preset sigma_pct spec_pct
            let (name, s) = preset(num(2, 0.0) as usize, 550.0);
            let tg = Target::band(420.0, 680.0, 27, true, 0.0);
            let rep = tolerance_analysis(&s,&tg,num(3,1.0),0.3,num(4,1.0)/100.0,500,42);
            println!("{name}\nNominal merit {:.4}%  mean {:.4}%  p95 {:.4}%  yield {:.1}% (500 runs, sigma {}%)",
                rep.nominal_merit*100.0, rep.mean_merit*100.0, rep.p95_merit*100.0, rep.yield_frac*100.0, num(3,1.0));
            for (i,d) in &rep.worst_layers { println!("  sensitive layer {} {} dMerit/nm {:.5}%", i+1, s.layers[*i].material.name(), d*100.0); }
        }
        "catalogue" => {
            let q = args.get(2).map(|x| x.as_str()).unwrap_or("");
            println!("material,category,n_d,abbe,substrate,model");
            for i in search_catalogue(q) {
                println!("{},{:?},{:.4},{:.1},{},{}", i.material.name(), i.category, i.n_d, i.abbe, i.substrate, i.model);
            }
            if !q.is_empty() {
                for m in search_measured(q) {
                    let (lo, hi) = m.range_nm();
                    println!("measured: {} ({}) {} {:.0}-{:.0} nm", m.key, m.name, m.source, lo, hi);
                }
            }
        }
        "measured" => { // iris measured [query]
            let q = args.get(2).map(|x| x.as_str()).unwrap_or("");
            let hits = search_measured(q);
            println!("{} measured materials (refractiveindex.info, CC0)", hits.len());
            println!("key,name,category,source,range_nm,n_550,k_550");
            for m in hits {
                let (lo, hi) = m.range_nm();
                let v = m.index(550.0);
                println!("{},{},{},{},{:.0}-{:.0},{},{}", m.key, m.name, m.category,
                    m.source, lo, hi,
                    v.map(|x| format!("{:.4}", x.re)).unwrap_or_else(|| "-".into()),
                    v.map(|x| format!("{:.5}", x.im)).unwrap_or_else(|| "-".into()));
            }
        }
        "material" => { // iris material <key> [nm]
            let key = args.get(2).map(|x| x.as_str()).unwrap_or("");
            let w = num(3, 550.0);
            match measured_by_key(key) {
                Some(m) => {
                    println!("{} ({}) [{}]", m.key, m.name, m.category);
                    println!("{}", m.source_line());
                    println!("Reference: {}", m.reference);
                    match m.index(w) {
                        Some(v) => println!("At {w:.0} nm: n = {:.5}  k = {:.6} (measured)", v.re, v.im),
                        None => println!("At {w:.0} nm: outside measured range, no extrapolation"),
                    }
                    for ww in [300.0,400.0,550.0,700.0,1000.0,1550.0] {
                        if let Some(v) = m.index(ww) {
                            println!("  {ww:.0} nm  n={:.5} k={:.6}", v.re, v.im);
                        }
                    }
                }
                None => println!("no measured material '{key}' (try: iris measured {key})"),
            }
        }
        "compare" => { // measured vs modelled index at 550 nm
            println!("material,n_meas,k_meas,n_model,k_model,dn,source");
            for m in ALL_MATERIALS {
                let a = m.index(550.0); let b = m.index_modelled(550.0);
                println!("{},{:.4},{:.5},{:.4},{:.5},{:+.4},{}", m.name(),
                    a.re, a.im, b.re, b.im, a.re-b.re, m.source_line(550.0));
            }
        }
        "substrates" => { for i in substrate_catalogue() { println!("{} n_d={:.4} Vd={:.1}", i.material.name(), i.n_d, i.abbe); } }
        "agf" => print!("{}", export_agf()),
        "optimize" => { // iris optimize preset method
            let (name, s) = preset(num(2,0.0) as usize, 550.0);
            let tg = Target::band(420.0,680.0,41,true,0.0);
            let method = match args.get(3).map(|x| x.as_str()).unwrap_or("dls") {
                "nm" => Optimizer::NelderMead, "de" => Optimizer::DifferentialEvolution,
                "sa" => Optimizer::SimulatedAnnealing, "bh" => Optimizer::BasinHopping,
                "bfgs" => Optimizer::Bfgs, "cg" => Optimizer::ConjugateGradient,
                _ => Optimizer::DlsAnalytic };
            let t0 = std::time::Instant::now();
            let (out,b,a) = optimize_target(&s,&tg,method);
            println!("{name} via {}\nTarget RMS {:.4}% -> {:.4}% in {:?}\n{}", optimizer_name(method), b*100.0,a*100.0,t0.elapsed(),stack_table(&out));
        }
        "rough" => { // iris rough preset sigma_nm inhom_pct
            let (name,s)=preset(num(2,1.0) as usize,550.0);
            let m=ProcessModel{roughness_nm:num(3,2.0),inhomogeneity_pct:num(4,1.0)};
            for w in [400.0,550.0,700.0] { let v=rt_process(&s,w,0.0,m);
                println!("{name} {w:.0}nm rough: R={:.3}% T={:.3}% A+scatter={:.3}%",v.r*100.0,v.t*100.0,v.a*100.0); }
        }
        "monitor" => { // iris monitor preset drift_pct tooling_pct noise_pct
            let (name,s)=preset(num(2,2.0) as usize,550.0);
            let tg=Target::band(500.0,600.0,21,true,1.0);
            let rep=deposition_monitor(&s,&tg,550.0,num(3,0.2),num(4,0.5),num(5,0.3),42);
            println!("{name} deposition monitor @550nm");
            for p in &rep.points { println!("layer {} {} target {:.1} deposited {:.1} signalR {:.2}%{}",p.layer+1,p.material.name(),p.target_nm,p.deposited_nm,p.signal_r*100.0,if p.turning_point {" TURNING"} else {""}); }
            println!("design merit {:.4}% -> as-deposited {:.4}%  max error {:.2}nm",rep.design_merit*100.0,rep.final_merit*100.0,rep.max_thickness_error_nm);
        }
        "import" => { // iris import file
            let path=args.get(2).map(|x| x.as_str()).unwrap_or("");
            match std::fs::read_to_string(path) {
                Ok(text)=>match import_any(&text){Some(s)=>{println!("{}",stack_table(&s));print!("{}",export_design(&s));}
                    None=>println!("could not parse {path} as a coating design")},
                Err(e)=>println!("cannot read {path}: {e}"), }
        }
        "version" => println!("{}", version()),
        _ => println!("Iris 3.1 - thin-film optical coating designer\nUsage:\n  iris presets | materials\n  iris analyze [preset] [design_nm] [angle]\n  iris csv [preset] [design_nm] [angle]\n  iris refine|evolve [preset] [from_nm] [to_nm] [want_r 1/0] [value_pct]\n  iris target [preset] [from_nm] [to_nm] [want_r] [value_pct]\n  iris needle [seed_preset] [from_nm] [to_nm] [max_layers]\n  iris ellips [preset] [design_nm] [angle]   iris angle [preset] [design_nm]\n  iris sensitivity [preset]   iris bothfaces [preset] [nm] [angle]\n  iris export [preset] [design_nm] [iris|json|zemax]\n  iris yield [preset] [design_nm] [sigma_pct]\n  iris dls [preset] [from] [to] [want_r] [value_pct]   iris fit [preset] measured.csv\n  iris tolerance [preset] [sigma_pct] [spec_pct]
  iris catalogue [query] | substrates | agf\n  iris measured [query] | material <key> [nm]  (221 measured, refractiveindex.info CC0)
  iris optimize [preset] [dls|nm|de|sa|bh|bfgs|cg]
  iris rough [preset] [sigma_nm] [inhom_pct]   iris monitor [preset] [drift%] [tooling%] [noise%]
  iris import [file]\nDesktop GUI and Android app included. US$29, no refunds. Support amexsimoes@gmail.com"),
    }
}
