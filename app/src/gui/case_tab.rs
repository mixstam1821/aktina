//! Quick case: type the state of the atmosphere, see the fluxes.

use super::widgets::*;
use super::{palette, run_tab};
use crate::case::{Case, CaseCloud, Row};
use crate::config::Step;
use crate::time;
use eframe::egui::{self, Margin, RichText, Ui};
use egui_plot::{HoverPosition, Legend, Line, Plot, PlotPoints};

pub struct CaseTab {
    case: Case,
    rows: Vec<Row>,
    error: String,
    saved: String,
    live: bool,
    advanced: bool,
    last: Option<Case>,
    picker: Picker,
}

impl Default for CaseTab {
    fn default() -> Self {
        Self { case: Case::default(), rows: vec![], error: String::new(), saved: String::new(), live: false, advanced: false, last: None, picker: Picker::default() }
    }
}

const PLACES: [(&str, f64, f64); 8] = [
    ("Thessaloniki", 40.63, 22.95),
    ("Athens", 37.98, 23.73),
    ("Heraklion", 35.34, 25.14),
    ("Munich", 48.14, 11.58),
    ("Darmstadt", 49.87, 8.65),
    ("Cairo", 30.04, 31.24),
    ("Tamanrasset", 22.79, 5.53),
    ("Ny-Ålesund", 78.92, 11.93),
];
const SURFACES: [(&str, f64, f64); 6] = [("Grass and crops", 0.08, 0.28), ("Forest", 0.04, 0.2), ("Bare soil", 0.12, 0.25), ("Desert", 0.24, 0.42), ("City", 0.1, 0.2), ("Fresh snow", 0.93, 0.68)];

fn cloud(f: f64, t: f64, r: f64, ice: bool, top: f64, base: f64) -> CaseCloud {
    CaseCloud { fraction: f, optical_depth: t, radius: r, ice, top, base, inhomogeneity: 0.0 }
}

fn skies() -> [(&'static str, Vec<CaseCloud>); 5] {
    [
        ("Clear", vec![]),
        ("Thin cirrus", vec![cloud(0.7, 0.6, 30.0, true, 250.0, 330.0)]),
        ("Broken cumulus", vec![CaseCloud { inhomogeneity: 0.8, ..cloud(0.35, 12.0, 10.0, false, 800.0, 900.0) }]),
        ("Overcast", vec![cloud(1.0, 20.0, 10.0, false, 850.0, 930.0)]),
        ("Mixed", vec![cloud(0.3, 8.0, 10.0, false, 800.0, 900.0), cloud(0.2, 5.0, 10.0, false, 540.0, 620.0), cloud(0.3, 1.5, 30.0, true, 250.0, 350.0)]),
    ]
}

fn drag(ui: &mut Ui, x: &mut f64, lo: f64, hi: f64, speed: f64, unit: &str) {
    ui.add(egui::DragValue::new(x).range(lo..=hi).speed(speed).suffix(unit).max_decimals(3));
}

/// A value that may be left to the standard atmosphere.
fn optional(ui: &mut Ui, x: &mut Option<f64>, default: f64, lo: f64, hi: f64, speed: f64, unit: &str) {
    ui.horizontal(|ui| {
        let mut on = x.is_some();
        if ui.checkbox(&mut on, "").on_hover_text("Off: use the standard atmosphere").changed() {
            *x = on.then_some(default);
        }
        match x {
            Some(v) => drag(ui, v, lo, hi, speed, unit),
            None => hint(ui, "standard atmosphere"),
        }
    });
}

fn lw(o: &aktina::Output) -> aktina::LwFluxes {
    o.longwave.map_or_else(Default::default, |l| l.all)
}

impl CaseTab {
    fn compute(&mut self) {
        self.saved.clear();
        self.last = Some(self.case.clone());
        match self.case.run() {
            Ok(r) => {
                self.rows = r;
                self.error.clear();
            }
            Err(e) => self.error = e,
        }
    }

    pub fn ui(&mut self, ui: &mut Ui) {
        let p = palette(ui);
        if let Some((id, path)) = self.picker.done(ui.ctx()) {
            let r = match id.as_str() {
                "open" => Case::load(&path).map(|c| {
                    self.case = c;
                    self.compute();
                }),
                "json" => std::fs::write(&path, self.case.to_json()).map_err(|e| e.to_string()),
                _ => self.case.save(&self.rows, &path),
            };
            match r {
                Ok(()) => self.saved = if id == "open" { format!("Opened {path}") } else { format!("Saved {path}") },
                Err(e) => self.error = e,
            }
        }
        egui::Panel::left("case").resizable(false).exact_size(440.0).frame(egui::Frame::new().fill(p.page).inner_margin(Margin { left: 18, right: 4, top: 14, bottom: 8 })).show(ui, |ui| {
            egui::Panel::bottom("caserun").frame(egui::Frame::new().inner_margin(Margin::symmetric(0, 8))).show(ui, |ui| {
                ui.horizontal(|ui| {
                    if primary(ui, true, "Run case").clicked() {
                        self.compute();
                    }
                    ui.checkbox(&mut self.live, "Update while I edit");
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.button("Save").on_hover_text("Save these settings as JSON").clicked() {
                            self.picker.start("json", Pick::Save("json"), "case.json");
                        }
                        if ui.button("Open").clicked() {
                            self.picker.start("open", Pick::Open("json"), "");
                        }
                    });
                });
            });
            egui::CentralPanel::no_frame().show(ui, |ui| {
                egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                    ui.set_max_width(400.0);
                    self.form(ui);
                });
            });
        });
        if self.live && self.last.as_ref() != Some(&self.case) {
            self.compute();
        }
        egui::CentralPanel::default().frame(egui::Frame::new().fill(p.page).inner_margin(Margin { left: 10, right: 18, top: 14, bottom: 8 })).show(ui, |ui| self.results(ui));
    }

    fn form(&mut self, ui: &mut Ui) {
        let c = &mut self.case;
        let grid = |ui: &mut Ui, id: &str, f: &mut dyn FnMut(&mut Ui)| {
            egui::Grid::new(id).num_columns(2).spacing([14.0, 8.0]).min_col_width(130.0).show(ui, |ui| f(ui));
        };
        card(ui, "Place and time", |ui| {
            grid(ui, "c1", &mut |ui| {
                ui.label("Place");
                let name = PLACES.iter().find(|x| (x.1 - c.lat).abs() < 1e-6 && (x.2 - c.lon).abs() < 1e-6).map_or("Other", |x| x.0);
                egui::ComboBox::from_id_salt("place").width(180.0).selected_text(name).show_ui(ui, |ui| {
                    for (n, a, o) in PLACES {
                        if ui.selectable_label(n == name, n).clicked() {
                            (c.lat, c.lon) = (a, o);
                        }
                    }
                });
                ui.end_row();
                ui.label("Latitude, longitude");
                ui.horizontal(|ui| {
                    drag(ui, &mut c.lat, -90.0, 90.0, 0.05, "° N");
                    drag(ui, &mut c.lon, -180.0, 180.0, 0.05, "° E");
                });
                ui.end_row();
                ui.label("First day");
                date(ui, "cd0", &mut c.start);
                ui.end_row();
                ui.label("Last day");
                ui.horizontal(|ui| {
                    date(ui, "cd1", &mut c.end);
                    if c.end != c.start && ui.small_button("Same day").clicked() {
                        c.end = c.start.clone();
                    }
                });
                ui.end_row();
                ui.label("Mean over");
                if segments(ui, &mut c.step, &[(Step::Hour, "Hour"), (Step::ThreeHour, "3 h"), (Step::Day, "Day"), (Step::Month, "Month")]) && matches!(c.step, Step::Day | Step::Month) {
                    c.hours.clear();
                }
                ui.end_row();
            });
            if matches!(c.step, Step::Hour | Step::ThreeHour) {
                hours(ui, &mut c.hours);
            }
        });
        card(ui, "Atmosphere", |ui| {
            grid(ui, "c2", &mut |ui| {
                ui.label("Surface pressure");
                drag(ui, &mut c.pressure, 500.0, 1080.0, 1.0, " hPa");
                ui.end_row();
                ui.label("Temperature at 2 m");
                optional(ui, &mut c.temperature, 20.0, -80.0, 55.0, 0.2, " °C");
                ui.end_row();
                ui.label("Water vapour");
                optional(ui, &mut c.water_vapour, 20.0, 0.0, 100.0, 0.2, " mm");
                ui.end_row();
                ui.label("Total ozone");
                optional(ui, &mut c.ozone, 320.0, 80.0, 600.0, 1.0, " DU");
                ui.end_row();
            });
        });
        card(ui, "Ground, for longwave", |ui| {
            grid(ui, "c2b", &mut |ui| {
                ui.label("Surface temperature");
                ui.horizontal(|ui| {
                    let mut on = c.skin_temperature.is_some();
                    if ui.checkbox(&mut on, "").on_hover_text("Off: the same as the air at 2 m").changed() {
                        c.skin_temperature = on.then_some(c.temperature.unwrap_or(20.0));
                    }
                    match &mut c.skin_temperature {
                        Some(v) => drag(ui, v, -90.0, 80.0, 0.2, " °C"),
                        None => hint(ui, "as the air at 2 m"),
                    }
                });
                ui.end_row();
                ui.label("Emissivity");
                ui.add(egui::Slider::new(&mut c.emissivity, 0.6..=1.0));
                ui.end_row();
            });
        });
        card(ui, "Aerosol at 0.55 µm", |ui| {
            grid(ui, "c3", &mut |ui| {
                ui.label("Kind");
                ui.menu_button("Choose", |ui| {
                    for (n, w, g, a, d) in [("Continental", 0.93, 0.68, 1.4, 0.0), ("Desert dust", 0.92, 0.74, 0.2, 1.0), ("Sea salt", 0.99, 0.75, 0.4, 0.0), ("Smoke", 0.88, 0.65, 1.9, 0.0), ("Clean", 0.96, 0.69, 1.4, 0.0)] {
                        if ui.button(n).clicked() {
                            (c.ssa, c.asymmetry, c.angstrom, c.dust) = (w, g, a, d);
                            ui.close();
                        }
                    }
                });
                ui.end_row();
                ui.label("Optical depth");
                ui.add(egui::Slider::new(&mut c.aod, 0.0..=3.0).logarithmic(true).smallest_positive(0.01));
                ui.end_row();
                ui.label("Single-scattering albedo");
                ui.add(egui::Slider::new(&mut c.ssa, 0.6..=1.0));
                ui.end_row();
                ui.label("Asymmetry parameter");
                ui.add(egui::Slider::new(&mut c.asymmetry, 0.4..=0.9));
                ui.end_row();
                ui.label("Ångström exponent");
                ui.add(egui::Slider::new(&mut c.angstrom, -0.5..=2.5));
                ui.end_row();
                ui.label("Share of dust");
                ui.add(egui::Slider::new(&mut c.dust, 0.0..=1.0)).on_hover_text("For longwave radiation, on which dust acts much more than other aerosol");
                ui.end_row();
            });
        });
        card(ui, "Clouds", |ui| {
            ui.horizontal_wrapped(|ui| {
                for (n, v) in skies() {
                    if ui.small_button(n).clicked() {
                        c.clouds = v;
                    }
                }
            });
            let mut remove = None;
            for (i, x) in c.clouds.iter_mut().enumerate() {
                ui.separator();
                ui.horizontal(|ui| {
                    segments(ui, &mut x.ice, &[(false, "Liquid"), (true, "Ice")]);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("Remove").clicked() {
                            remove = Some(i);
                        }
                    });
                });
                grid(ui, &format!("cc{i}"), &mut |ui| {
                    ui.label("Fraction");
                    ui.add(egui::Slider::new(&mut x.fraction, 0.0..=1.0));
                    ui.end_row();
                    ui.label("Optical depth");
                    ui.add(egui::Slider::new(&mut x.optical_depth, 0.0..=150.0).logarithmic(true).smallest_positive(0.1));
                    ui.end_row();
                    ui.label("Radius");
                    let r = if x.ice { 5.0..=90.0 } else { 2.5..=21.5 };
                    x.radius = x.radius.clamp(*r.start(), *r.end());
                    ui.add(egui::Slider::new(&mut x.radius, r).suffix(" µm"));
                    ui.end_row();
                    ui.label("Top and base");
                    ui.horizontal(|ui| {
                        drag(ui, &mut x.top, 50.0, 1000.0, 2.0, " hPa");
                        drag(ui, &mut x.base, 60.0, 1050.0, 2.0, " hPa");
                    });
                    ui.end_row();
                    ui.label("Inhomogeneity");
                    ui.add(egui::Slider::new(&mut x.inhomogeneity, 0.0..=3.0));
                    ui.end_row();
                });
            }
            if let Some(i) = remove {
                c.clouds.remove(i);
            }
            ui.add_space(4.0);
            if ui.button("Add cloud").clicked() {
                c.clouds.push(cloud(0.3, 8.0, 10.0, false, 800.0, 900.0));
            }
        });
        card(ui, "Surface", |ui| {
            let name = if c.ocean { "Open water" } else { SURFACES.iter().find(|s| s.1 == c.albedo_vis && s.2 == c.albedo_nir).map_or("Other", |s| s.0) };
            grid(ui, "c5", &mut |ui| {
                ui.label("Kind");
                egui::ComboBox::from_id_salt("surf").width(180.0).selected_text(name).show_ui(ui, |ui| {
                    for (n, v, i) in SURFACES {
                        if ui.selectable_label(n == name, n).clicked() {
                            (c.ocean, c.albedo_vis, c.albedo_nir) = (false, v, i);
                        }
                    }
                    if ui.selectable_label(c.ocean, "Open water").clicked() {
                        c.ocean = true;
                    }
                });
                ui.end_row();
                if !c.ocean {
                    ui.label("Albedo, visible");
                    ui.add(egui::Slider::new(&mut c.albedo_vis, 0.0..=1.0));
                    ui.end_row();
                    ui.label("Albedo, near-infrared");
                    ui.add(egui::Slider::new(&mut c.albedo_nir, 0.0..=1.0));
                    ui.end_row();
                }
            });
        });
        ui.checkbox(&mut self.advanced, "Physics options");
        if self.advanced {
            run_tab::physics(ui, &mut c.physics, false);
        }
    }

    fn results(&mut self, ui: &mut Ui) {
        let p = palette(ui);
        if !self.error.is_empty() {
            card(ui, "This case cannot be computed", |ui| ui.label(RichText::new(&self.error).color(p.bad)));
        }
        if self.rows.is_empty() {
            card(ui, "Results", |ui| {
                ui.label("Set the place, time and atmosphere on the left, then press Run case.");
                hint(ui, "A day of hourly values takes a few milliseconds.");
            });
            return;
        }
        let n = self.rows.len() as f64;
        let mean = |f: &dyn Fn(&aktina::Output) -> f64| self.rows.iter().map(|r| f(&r.2)).sum::<f64>() / n;
        let stale = self.last.as_ref() != Some(&self.case);
        card(ui, if stale { "Results (settings changed since)" } else { "Results" }, |ui| {
            egui::Grid::new("tiles").num_columns(3).spacing([34.0, 8.0]).show(ui, |ui| {
                let hours: f64 = self.rows.iter().map(|r| (r.1 - r.0) / 3600.0).sum();
                let mut tiles = vec![
                    ("Mean solar at the surface".to_string(), format!("{:.1} W/m²", mean(&|o| o.all.sfc_down))),
                    (format!("Solar energy, {hours:.0} h"), format!("{:.2} kWh/m²", mean(&|o| o.all.sfc_down) * hours / 1000.0)),
                    ("Mean longwave to the surface".into(), format!("{:.1} W/m²", mean(&|o| lw(o).sfc_down))),
                    ("Mean outgoing longwave".into(), format!("{:.1} W/m²", mean(&|o| lw(o).toa_up))),
                ];
                if self.case.physics.aerosol_effect {
                    tiles.push(("Mean aerosol effect".into(), format!("{:+.1} W/m²", mean(&|o| o.all.sfc_net() - o.all_no_aerosol.map_or(o.all.sfc_net(), |f| f.sfc_net())))));
                }
                for (i, (a, b)) in tiles.into_iter().enumerate() {
                    ui.vertical(|ui| {
                        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
                        hint(ui, &a);
                        ui.label(RichText::new(b).size(21.0));
                    });
                    if i % 3 == 2 {
                        ui.end_row();
                    }
                }
            });
        });
        if self.rows.len() > 1 {
            card(ui, "", |ui| {
                let t0 = self.rows[0].0;
                let x = move |r: &Row| (0.5 * (r.0 + r.1) - t0) / 3600.0;
                type Get = fn(&aktina::Output) -> f64;
                let series: [(&str, Get); 6] = [
                    ("Solar, surface", |o| o.all.sfc_down),
                    ("Solar, direct beam", |o| o.all.sfc_direct),
                    ("Solar, no clouds", |o| o.clear.sfc_down),
                    ("Solar, top", |o| o.all.toa_down),
                    ("Longwave to surface", |o| lw(o).sfc_down),
                    ("Longwave to space", |o| lw(o).toa_up),
                ];
                Plot::new("fluxes")
                    .height((ui.available_height() * 0.45).clamp(200.0, 340.0))
                    .legend(Legend::default())
                    .y_axis_label("W/m²")
                    .include_y(0.0)
                    .allow_scroll(false)
                    .x_axis_formatter(move |m, _| time::iso(t0 + m.value * 3600.0)[5..].replace('T', " "))
                    .label_formatter(move |h| match h {
                        HoverPosition::NearDataPoint { plot_name, position: v, .. } => Some(format!("{plot_name}\n{}\n{:.1} W/m²", time::iso(t0 + v.x * 3600.0).replace('T', " "), v.y)),
                        HoverPosition::Elsewhere { .. } => None,
                    })
                    .show(ui, |plot| {
                        // Drawn last to first, so that the main result lies on top.
                        for (k, (n, f)) in series.iter().enumerate().rev() {
                            let pts: PlotPoints = self.rows.iter().map(|r| [x(r), f(&r.2)]).collect();
                            plot.line(Line::new(*n, pts).color(p.series[k]).width(if k == 0 { 3.0 } else { 1.8 }));
                        }
                    });
            });
        }
        card(ui, "", |ui| {
            ui.horizontal(|ui| {
                if ui.button("Copy table").clicked() {
                    ui.ctx().copy_text(self.case.csv(&self.rows).replace(',', "\t"));
                    self.saved = "Copied, with all variables".into();
                }
                if ui.button("Save CSV").clicked() {
                    self.picker.start("out", Pick::Save("csv"), "aktina_case.csv");
                }
                if ui.button("Save netCDF").clicked() {
                    self.picker.start("out", Pick::Save("nc"), "aktina_case.nc");
                }
                ui.label(RichText::new(&self.saved).color(p.good));
            });
            egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
                egui::Grid::new("table").striped(true).num_columns(12).spacing([18.0, 5.0]).show(ui, |ui| {
                    for h in ["Start (UTC)", "Solar", "Direct", "Diffuse", "Normal beam", "Net surface", "TOA in", "TOA out", "No clouds", "LW down", "LW up", "LW to space"] {
                        ui.label(RichText::new(h).small().color(p.muted));
                    }
                    ui.end_row();
                    for (a, _, o) in &self.rows {
                        ui.monospace(time::iso(*a).replace('T', " "));
                        let f = &o.all;
                        for x in [f.sfc_down, f.sfc_direct, f.sfc_diffuse(), f.sfc_direct_normal, f.sfc_net(), f.toa_down, f.toa_up, o.clear.sfc_down, lw(o).sfc_down, lw(o).sfc_up, lw(o).toa_up] {
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| ui.monospace(format!("{x:.1}")));
                        }
                        ui.end_row();
                    }
                });
            });
        });
    }
}
