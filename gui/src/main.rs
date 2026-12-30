//! Iris desktop GUI — same Rust engine as Android + CLI.
use eframe::egui;
use iris_core::*;

const GOLD: egui::Color32 = egui::Color32::from_rgb(212, 175, 55);
const CREAM: egui::Color32 = egui::Color32::from_rgb(238, 230, 210);

struct IrisApp {
    preset: usize,
    design_nm: f32,
    angle: f32,
    stack: Stack,
    name: String,
    status: String,
    // Merit editor state
    merit_from: f32, merit_to: f32, merit_value_pct: f32, merit_weight: f32,
    merit_want_r: bool, operands: Vec<MeritOperand>, optimizer: usize,
    catalogue_query: String,
}
impl Default for IrisApp {
    fn default() -> Self {
        let (name, stack) = preset(1, 550.0);
        Self { preset: 1, design_nm: 550.0, angle: 0.0, stack, name,
               status: "Pick a design. Refine optimises layer thicknesses; Yield runs Monte Carlo.".into(),
               merit_from: 420.0, merit_to: 680.0, merit_value_pct: 0.0, merit_weight: 1.0,
               merit_want_r: true, operands: Vec::new(), optimizer: 1,
               catalogue_query: String::new() }
    }
}
impl IrisApp {
    fn reload(&mut self) {
        let (name, stack) = preset(self.preset, self.design_nm as f64);
        self.name = name; self.stack = stack;
    }
}
impl eframe::App for IrisApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        let mut style = (*ctx.style_of(egui::Theme::Dark)).clone();
        style.visuals.panel_fill = egui::Color32::from_rgb(12, 12, 18);
        style.visuals.window_fill = egui::Color32::from_rgb(12, 12, 18);
        ctx.set_style_of(egui::Theme::Dark, style);

        egui::Panel::left("inputs").resizable(true).default_size(340.0).show(ui, |ui| {
            ui.colored_label(GOLD, egui::RichText::new("IRIS").size(36.0).strong());
            ui.colored_label(CREAM, "Thin-film optical coating designer");
            ui.separator();
            let mut changed = false;
            egui::ComboBox::from_id_salt("preset")
                .selected_text(PRESET_NAMES[self.preset])
                .show_ui(ui, |ui| {
                    for (i, n) in PRESET_NAMES.iter().enumerate() {
                        if ui.selectable_value(&mut self.preset, i, *n).changed() { changed = true; }
                    }
                });
            if ui.add(egui::Slider::new(&mut self.design_nm, 300.0..=1500.0).text("Design nm")).changed() { changed = true; }
            ui.add(egui::Slider::new(&mut self.angle, 0.0..=75.0).text("Angle deg"));
            if changed { self.reload(); }
            ui.separator();
            ui.colored_label(GOLD, "Layer stack (incident first)");
            ui.label(format!("Incident: {}", self.stack.incident.name()));
            for (i, l) in self.stack.layers.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(format!("{:>2}. {:<10}", i + 1, l.material.name()));
                    ui.add(egui::DragValue::new(&mut l.thickness_nm).speed(0.5).range(1.0..=2000.0).suffix(" nm"));
                });
            }
            ui.label(format!("Substrate: {}", self.stack.substrate.name()));
            ui.separator();
            if ui.button("Refine thicknesses (420-680 nm)").clicked() {
                let (out, before, after) = refine(&self.stack, 420.0, 680.0, self.angle as f64);
                self.stack = out;
                self.status = format!("Refined: band avg R {:.4}% -> {:.4}%", before * 100.0, after * 100.0);
            }
            if ui.button("Evolve vs target R=0 (420-680 nm)").clicked() {
                let tg = Target::band(420.0, 680.0, 41, true, 0.0);
                let (out, b, a) = evolve_target(&self.stack, &tg, 42, 200);
                self.stack = out;
                self.status = format!("Evolved: target RMS {:.4}% -> {:.4}%", b*100.0, a*100.0);
            }
            if ui.button("Needle synthesis from this stack").clicked() {
                let tg = Target::band(420.0, 680.0, 41, true, 0.0);
                let (out, b, a) = needle_synthesize(&self.stack, &tg,
                    &[Material::Ta2O5, Material::SiO2, Material::MgF2, Material::Al2O3], 12);
                self.stack = out;
                self.status = format!("Needle: target RMS {:.4}% -> {:.4}%", b*100.0, a*100.0);
            }
            if ui.button("Copy design (Iris / JSON / Zemax)").clicked() {
                ui.ctx().copy_text(format!("{}\n{}\n{}", export_design(&self.stack),
                    export_json(&self.stack), export_zemax_table(&self.stack)));
                self.status = "Design copied (Iris text + JSON + Zemax table).".into();
            }
            if ui.button("Monte Carlo yield (200 runs, 1% sigma)").clicked() {
                let (y, nom) = monte_carlo_yield(&self.stack, 420.0, 680.0, self.angle as f64, 1.0, 2.0, 200, 42);
                self.status = format!("Yield {:.1}%  (nominal band avg R {:.4}%, spec 2x)", y * 100.0, nom * 100.0);
            }
            if ui.button("Copy spectrum CSV").clicked() {
                let mut csv = String::from("wavelength_nm,R_pct,T_pct,A_pct\n");
                for (w, v) in spectrum(&self.stack, 350.0, 900.0, 111, self.angle as f64) {
                    csv += &format!("{w:.0},{:.4},{:.4},{:.4}\n", v.r * 100.0, v.t * 100.0, v.a * 100.0);
                }
                ui.ctx().copy_text(csv);
                self.status = "Spectrum CSV copied to clipboard.".into();
            }
            ui.separator();
            ui.colored_label(GOLD, "Merit editor");
            ui.horizontal(|ui| {
                ui.label("Band nm"); ui.add(egui::DragValue::new(&mut self.merit_from).range(250.0..=2000.0));
                ui.label("to"); ui.add(egui::DragValue::new(&mut self.merit_to).range(250.0..=2500.0));
            });
            ui.horizontal(|ui| {
                ui.checkbox(&mut self.merit_want_r, "Target R (else T)");
                ui.label("value %"); ui.add(egui::DragValue::new(&mut self.merit_value_pct).range(0.0..=100.0));
                ui.label("weight"); ui.add(egui::DragValue::new(&mut self.merit_weight).range(0.01..=100.0));
            });
            if ui.button("Add band operand").clicked() {
                for i in 0..21 { let w = self.merit_from as f64
                    + (self.merit_to-self.merit_from) as f64 * i as f64/20.0;
                    self.operands.push(MeritOperand { kind: if self.merit_want_r {Operand::R} else {Operand::T},
                        wavelength_nm: w, angle_deg: self.angle as f64, pol: Pol::Unpolarized,
                        value: self.merit_value_pct as f64/100.0, weight: self.merit_weight as f64 }); }
                self.status = format!("{} merit operands", self.operands.len());
            }
            ui.horizontal(|ui| {
                if ui.button("Add Psi operand").clicked() {
                    self.operands.push(MeritOperand { kind: Operand::Psi, wavelength_nm: self.design_nm as f64,
                        angle_deg: 70.0, pol: Pol::P, value: 20.0, weight: 0.0001 }); }
                if ui.button("Clear operands").clicked() { self.operands.clear(); }
            });
            egui::ComboBox::from_id_salt("optimizer")
                .selected_text(optimizer_name(ALL_OPTIMIZERS[self.optimizer]))
                .show_ui(ui, |ui| { for (i,o) in ALL_OPTIMIZERS.iter().enumerate() {
                    ui.selectable_value(&mut self.optimizer, i, optimizer_name(*o)); } });
            if ui.button("Optimize vs merit band").clicked() {
                let tg: Vec<Target> = Target::band(self.merit_from as f64, self.merit_to as f64, 41,
                    self.merit_want_r, self.merit_value_pct as f64/100.0);
                let (out,b,a) = optimize_target(&self.stack,&tg,ALL_OPTIMIZERS[self.optimizer]);
                self.stack = out;
                self.status = format!("{}: merit {:.4}% -> {:.4}%", optimizer_name(ALL_OPTIMIZERS[self.optimizer]), b*100.0, a*100.0);
            }
            if !self.operands.is_empty() && ui.button("Refine vs operands").clicked() {
                let (out,b,a) = refine_operands(&self.stack,&self.operands);
                self.stack = out; self.status = format!("Operands merit {b:.5} -> {a:.5}");
            }
            ui.separator();
            ui.colored_label(GOLD, format!("Material catalogue (69 design + {} measured)", measured_catalogue().len()));
            ui.text_edit_singleline(&mut self.catalogue_query);
            egui::ScrollArea::vertical().max_height(150.0).show(ui, |ui| {
                for i in search_catalogue(&self.catalogue_query) {
                    ui.label(format!("{}  n_d={:.3}  {:?}{}", i.material.name(), i.n_d, i.category,
                        if i.substrate {"  [substrate]"} else {""}));
                    ui.small(&i.model);
                }
                if !self.catalogue_query.is_empty() {
                    for m in search_measured(&self.catalogue_query).iter().take(40) {
                        let (lo, hi) = m.range_nm();
                        ui.label(format!("measured: {} ({})", m.key, m.name));
                        ui.small(format!("{}  {:.0}-{:.0} nm", m.source_line(), lo, hi));
                    }
                }
            });
            ui.separator();
            ui.colored_label(CREAM, &self.status);
            ui.label("US$29 download. No refunds. Support amexsimoes@gmail.com");
        });

        egui::CentralPanel::default().show(ui, |ui| {
            let at = rt(&self.stack, self.design_nm as f64, self.angle as f64);
            let m = metrics(&self.stack, 420.0, 680.0, self.angle as f64);
            ui.colored_label(GOLD, egui::RichText::new(&self.name).size(24.0).strong());
            ui.colored_label(CREAM, format!(
                "At {:.0} nm:  R = {:.3}%   T = {:.3}%   A = {:.3}%      Band 420-680 nm avg R = {:.3}%   avg T = {:.3}%",
                self.design_nm, at.r * 100.0, at.t * 100.0, at.a * 100.0, m.avg_r * 100.0, m.avg_t * 100.0));
            let spec = spectrum(&self.stack, 350.0, 900.0, 221, self.angle as f64);
            let (rect, _) = ui.allocate_exact_size(
                egui::vec2(ui.available_width(), ui.available_height() - 30.0), egui::Sense::hover());
            let painter = ui.painter_at(rect);
            painter.rect_filled(rect, 6.0, egui::Color32::from_rgb(20, 20, 28));
            let xy = |w: f64, pct: f64| egui::pos2(
                rect.left() + ((w - 350.0) / 550.0) as f32 * rect.width(),
                rect.bottom() - (pct.clamp(0.0, 100.0) / 100.0) as f32 * rect.height());
            for g in [0.0, 25.0, 50.0, 75.0, 100.0] {
                painter.line_segment([xy(350.0, g), xy(900.0, g)],
                    egui::Stroke::new(1.0, egui::Color32::from_rgb(55, 55, 70)));
                painter.text(xy(355.0, g), egui::Align2::LEFT_BOTTOM, format!("{g:.0}%"),
                    egui::FontId::proportional(12.0), CREAM);
            }
            let line = |get: &dyn Fn(&Rt) -> f64, color: egui::Color32| {
                let pts: Vec<egui::Pos2> = spec.iter().map(|(w, v)| xy(*w, get(v) * 100.0)).collect();
                painter.add(egui::Shape::line(pts, egui::Stroke::new(2.5, color)));
            };
            line(&|v| v.r, GOLD);
            line(&|v| v.t, egui::Color32::from_rgb(90, 200, 140));
            painter.text(rect.left_top() + egui::vec2(60.0, 8.0), egui::Align2::LEFT_TOP,
                "R % (gold)    T % (green)    350-900 nm", egui::FontId::proportional(14.0), CREAM);
        });
    }
}
fn main() -> eframe::Result<()> {
    eframe::run_native("Iris - coating designer",
        eframe::NativeOptions { viewport: egui::ViewportBuilder::default().with_inner_size([1180.0, 720.0]), ..Default::default() },
        Box::new(|_| Ok(Box::new(IrisApp::default()))))
}
