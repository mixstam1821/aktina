//! Full runs: the configuration form, checks and launch.

use super::widgets::*;
use super::{palette, Palette};
use crate::config::*;
use crate::output::{Var, VARIABLES};
use crate::{driver, input, launch, time};
use eframe::egui::{self, Margin, RichText, Stroke, TextEdit, Ui};
use std::collections::HashMap;
use std::sync::mpsc::{channel, Receiver};

#[derive(PartialEq, Clone, Copy)]
enum Page {
    Period,
    Meteorology,
    Clouds,
    Aerosol,
    Surface,
    Physics,
    Output,
    Json,
}

const PAGES: [(Page, &str); 8] = [
    (Page::Period, "Period and area"),
    (Page::Meteorology, "Atmosphere"),
    (Page::Clouds, "Clouds"),
    (Page::Aerosol, "Aerosol"),
    (Page::Surface, "Surface"),
    (Page::Physics, "Physics"),
    (Page::Output, "Output"),
    (Page::Json, "JSON"),
];

enum Message {
    None,
    Good(String),
    Bad(String),
}

struct Launch {
    config: String,
    log: String,
    close: bool,
    report: String,
}

pub struct RunTab {
    config: Config,
    page: Page,
    file: String,
    message: Message,
    picker: Picker,
    vars: HashMap<&'static str, Variables>,
    checking: Option<(Receiver<Result<String, String>>, bool)>,
    launch: Option<Launch>,
    json: String,
}

impl Default for RunTab {
    fn default() -> Self {
        // `AKTINA_CONFIG` opens a configuration at start.
        let file = std::env::var("AKTINA_CONFIG").unwrap_or_default();
        let (config, message) = match (file.is_empty(), Config::load(&file)) {
            (true, _) => (template("blank").unwrap(), Message::None),
            (_, Ok(c)) => (c, Message::Good(format!("Opened {file}"))),
            (_, Err(e)) => (Config::default(), Message::Bad(e)),
        };
        Self { config, page: Page::Period, file, message, picker: Picker::default(), vars: HashMap::new(), checking: None, launch: None, json: String::new() }
    }
}

/// Names used by common data sets, for the "Fill in" button.
const ALIASES: &[(&str, &[&str])] = &[
    ("surface_pressure", &["PS", "sp", "ps"]),
    ("temperature_2m", &["T2M", "t2m", "tas"]),
    ("water_vapour", &["TQV", "tcwv", "prw"]),
    ("ozone", &["TO3", "tco3"]),
    ("temperature", &["T", "t", "ta"]),
    ("specific_humidity", &["QV", "q", "hus"]),
    ("ozone_mmr", &["O3", "o3"]),
    ("layer_thickness", &["DELP"]),
    ("interface_pressure", &["PLE"]),
    ("fraction", &["CLOUD", "cc"]),
    ("liquid", &["QL", "clwc"]),
    ("ice", &["QI", "ciwc"]),
    ("aod", &["TOTEXTTAU", "aod550"]),
    ("scattering_aod", &["TOTSCATAU"]),
    ("angstrom", &["TOTANGSTR"]),
    ("vis_direct", &["ALBVISDR", "aluvp"]),
    ("vis_diffuse", &["ALBVISDF", "aluvd"]),
    ("nir_direct", &["ALBNIRDR", "alnip"]),
    ("nir_diffuse", &["ALBNIRDF", "alnid"]),
    ("albedo", &["ALBEDO", "fal"]),
    ("ocean_fraction", &["FROCEAN"]),
    ("dust_aod", &["DUEXTTAU", "duaod550"]),
    ("dust_mass", &["DUCMASS"]),
    ("sea_salt_aod", &["SSEXTTAU", "ssaod550"]),
    ("sulfate_aod", &["SUEXTTAU", "suaod550"]),
    ("organic_carbon_aod", &["OCEXTTAU", "omaod550"]),
    ("black_carbon_aod", &["BCEXTTAU", "bcaod550"]),
    ("skin_temperature", &["TS", "skt"]),
    ("humidity_2m", &["QV2M"]),
    ("emissivity", &["EMIS"]),
];

/// Path of a section with browse, inspect and fill buttons. Returns true when "Fill in" was pressed.
fn path_row(ui: &mut Ui, id: &'static str, path: &mut String, day: &str, picker: &mut Picker, vars: &mut HashMap<&'static str, Variables>, message: &mut Message) -> bool {
    let mut fill = false;
    ui.label("Files");
    ui.horizontal(|ui| {
        ui.add(TextEdit::singleline(path).desired_width((ui.available_width() - 330.0).max(220.0)).margin(Margin::symmetric(8, 5)).hint_text("/data/file_{yyyy}{mm}{dd}.nc"));
        if ui.button("Browse").on_hover_text("Choose one file. The date in its name is replaced by {yyyy}{mm}{dd}, so that it stands for all of them.").clicked() {
            picker.start(id, Pick::Open("nc"), "");
        }
        if ui.add_enabled(!path.trim().is_empty(), egui::Button::new("List variables")).clicked() {
            match input::inspect(path, time::parse_day(day).unwrap_or(0.0)) {
                Ok((f, v)) => {
                    *message = Message::Good(format!("{} variables in {f}", v.len()));
                    vars.insert(id, v);
                }
                Err(e) => *message = Message::Bad(e),
            }
        }
        if vars.contains_key(id) && ui.button("Fill in").on_hover_text("Fill empty boxes with variable names known from MERRA-2 and ERA5").clicked() {
            fill = true;
        }
    });
    ui.end_row();
    fill
}

fn known(vars: Option<&Variables>, field: &str) -> Opt {
    let v = vars?;
    let names = ALIASES.iter().find(|(f, _)| *f == field)?.1;
    names.iter().find(|n| v.iter().any(|x| x.0 == **n)).map(|n| Field::Variable(n.to_string()))
}

fn grid(ui: &mut Ui, id: &str, body: impl FnOnce(&mut Ui)) {
    egui::Grid::new(id).num_columns(2).spacing([18.0, 10.0]).min_col_width(150.0).show(ui, body);
}

impl RunTab {
    fn set(&mut self, c: Config) {
        self.config = c;
        self.json = self.config.to_json();
        self.launch = None;
    }

    pub fn ui(&mut self, ui: &mut Ui) {
        let p = palette(ui);
        self.poll(ui.ctx());
        egui::Panel::bottom("actions").frame(egui::Frame::new().fill(p.card).inner_margin(Margin::symmetric(18, 10)).stroke(Stroke::new(1.0, p.line))).show(ui, |ui| self.actions(ui, p));
        egui::Panel::left("sections").resizable(false).exact_size(190.0).frame(egui::Frame::new().fill(p.page).inner_margin(Margin::symmetric(12, 16))).show(ui, |ui| {
            for (page, name) in PAGES {
                let on = self.page == page;
                let t = RichText::new(name).color(if on { p.accent } else { p.text });
                let b = egui::Button::new(if on { t.strong() } else { t }).fill(if on { p.tint } else { p.page }).stroke(Stroke::NONE).min_size(egui::vec2(166.0, 32.0));
                if ui.add(b.wrap_mode(egui::TextWrapMode::Extend)).clicked() {
                    self.page = page;
                    self.json = self.config.to_json();
                }
            }
        });
        egui::CentralPanel::default().frame(egui::Frame::new().fill(p.page).inner_margin(Margin { left: 4, right: 18, top: 16, bottom: 8 })).show(ui, |ui| {
            egui::ScrollArea::vertical().id_salt(self.page as u8).auto_shrink([false, false]).show(ui, |ui| match self.page {
                Page::Period => self.period(ui),
                Page::Meteorology => self.meteorology(ui),
                Page::Clouds => self.clouds(ui),
                Page::Aerosol => self.aerosol(ui),
                Page::Surface => self.surface(ui),
                Page::Physics => physics(ui, &mut self.config.physics, matches!(self.config.clouds, Clouds::Profile(_))),
                Page::Output => self.output(ui),
                Page::Json => self.json_page(ui),
            });
        });
        self.launch_dialog(ui.ctx(), p);
    }

    fn poll(&mut self, ctx: &egui::Context) {
        if let Some((id, path)) = self.picker.done(ctx) {
            let t = tokenise(&path);
            match id.as_str() {
                "open" => match Config::load(&path) {
                    Ok(c) => {
                        self.set(c);
                        self.message = Message::Good(format!("Opened {path}"));
                        self.file = path;
                    }
                    Err(e) => self.message = Message::Bad(e),
                },
                "save" => match self.config.save(&path) {
                    Ok(()) => {
                        self.message = Message::Good(format!("Saved {path}"));
                        self.file = path;
                    }
                    Err(e) => self.message = Message::Bad(e),
                },
                "output" => self.config.output.path = path,
                "meteorology" => self.config.meteorology.path = t,
                "surface" => self.config.surface.path = t,
                "aerosol" => match &mut self.config.aerosol {
                    AerosolConfig::Column(a) => a.path = t,
                    AerosolConfig::Merra2 { path } => *path = t,
                    _ => {}
                },
                "clouds" => match &mut self.config.clouds {
                    Clouds::Types { path, .. } => *path = t,
                    Clouds::Profile(c) => c.path = t,
                    _ => {}
                },
                _ => {}
            }
        }
        if let Some((rx, start)) = &self.checking {
            match rx.try_recv() {
                Ok(r) => {
                    let start = *start;
                    self.checking = None;
                    match r {
                        Ok(report) if start => {
                            let base = if self.file.is_empty() {
                                let n: String = self.config.name.chars().map(|c| if c.is_alphanumeric() || "-_.".contains(c) { c } else { '_' }).collect();
                                let dir = std::env::current_dir().map_or(String::new(), |d| format!("{}/", d.display()));
                                format!("{dir}{}", if n.is_empty() { "aktina-run".into() } else { n })
                            } else {
                                self.file.trim_end_matches(".json").to_string()
                            };
                            self.message = Message::Good("All inputs are readable".into());
                            self.launch = Some(Launch { config: format!("{base}.json"), log: format!("{base}.log"), close: true, report });
                        }
                        Ok(report) => {
                            self.message = Message::Good("All inputs are readable".into());
                            self.launch = Some(Launch { config: String::new(), log: String::new(), close: false, report });
                        }
                        Err(e) => self.message = Message::Bad(e),
                    }
                }
                Err(std::sync::mpsc::TryRecvError::Empty) => ctx.request_repaint_after(std::time::Duration::from_millis(100)),
                Err(_) => self.checking = None,
            }
        }
    }

    fn check(&mut self, start: bool) {
        let (tx, rx) = channel();
        let c = self.config.clone();
        std::thread::spawn(move || {
            let _ = tx.send(driver::Prepared::new(c).map(|p| p.report()));
        });
        self.message = Message::None;
        self.checking = Some((rx, start));
    }

    fn actions(&mut self, ui: &mut Ui, p: &Palette) {
        ui.horizontal(|ui| {
            if ui.button("Open").on_hover_text("Open a JSON configuration").clicked() {
                self.picker.start("open", Pick::Open("json"), "");
            }
            if ui.button("Save").on_hover_text("Save this configuration as JSON").clicked() {
                let n = if self.config.name.is_empty() { "aktina" } else { &self.config.name };
                self.picker.start("save", Pick::Save("json"), &format!("{n}.json"));
            }
            ui.menu_button("Templates", |ui| {
                for (k, n) in TEMPLATES {
                    if ui.button(n).clicked() {
                        self.set(template(k).unwrap());
                        self.file.clear();
                        self.vars.clear();
                        self.message = Message::Good(format!("Template: {n}. Change the file paths to yours."));
                        ui.close();
                    }
                }
            });
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let busy = self.checking.is_some();
                if primary(ui, !busy, "Run").on_hover_text("Check the inputs, then start in the background").clicked() {
                    self.check(true);
                }
                if ui.add_enabled(!busy, egui::Button::new("Check inputs").min_size(egui::vec2(0.0, 32.0))).clicked() {
                    self.check(false);
                }
                if busy {
                    ui.spinner();
                }
                let (t, c) = match &self.message {
                    Message::None if busy => ("Reading the inputs", p.muted),
                    Message::None => ("", p.muted),
                    Message::Good(s) => (s.as_str(), p.good),
                    Message::Bad(s) => (s.as_str(), p.bad),
                };
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    ui.add(egui::Label::new(RichText::new(t).color(c)).truncate()).on_hover_text(t);
                });
            });
        });
    }

    fn period(&mut self, ui: &mut Ui) {
        let c = &mut self.config;
        card(ui, "Period", |ui| {
            grid(ui, "period", |ui| {
                ui.label("Run name");
                ui.add(TextEdit::singleline(&mut c.name).desired_width(260.0).margin(Margin::symmetric(8, 5)));
                ui.end_row();
                ui.label("First day");
                date(ui, "d0", &mut c.period.start);
                ui.end_row();
                ui.label("Last day");
                date(ui, "d1", &mut c.period.end);
                ui.end_row();
                ui.label("Compute every");
                if segments(ui, &mut c.period.step, &[(Step::Hour, "Hour"), (Step::ThreeHour, "3 hours"), (Step::Day, "Day"), (Step::Month, "Month")]) && matches!(c.period.step, Step::Day | Step::Month) {
                    c.period.hours.clear();
                }
                ui.end_row();
                if matches!(c.period.step, Step::Hour | Step::ThreeHour) {
                    ui.label("Hours");
                    ui.vertical(|ui| hours(ui, &mut c.period.hours));
                    ui.end_row();
                }
            });
            if matches!(c.period.step, Step::Day | Step::Month) {
                hint(ui, "Mean cloud and aerosol are used for the whole step, while the sun's path is integrated exactly. Hourly steps are more accurate; output can still be daily or monthly.");
            }
        });
        card(ui, "Area", |ui| {
            #[derive(PartialEq, Clone)]
            enum Area { Grid, Points }
            let d = &mut c.domain;
            let mut a = if d.points.is_empty() { Area::Grid } else { Area::Points };
            if segments(ui, &mut a, &[(Area::Grid, "Grid"), (Area::Points, "Stations")]) {
                d.points = if a == Area::Points { vec![Point { name: "Thessaloniki".into(), lat: 40.63, lon: 22.96 }] } else { vec![] };
            }
            if a == Area::Points {
                let mut remove = None;
                egui::Grid::new("points").num_columns(4).spacing([10.0, 6.0]).show(ui, |ui| {
                    for h in ["Name", "Latitude", "Longitude", ""] {
                        hint(ui, h);
                    }
                    ui.end_row();
                    for (i, x) in d.points.iter_mut().enumerate() {
                        ui.add(TextEdit::singleline(&mut x.name).desired_width(200.0).margin(Margin::symmetric(8, 5)));
                        ui.add(egui::DragValue::new(&mut x.lat).range(-90.0..=90.0).speed(0.05).suffix("°"));
                        ui.add(egui::DragValue::new(&mut x.lon).range(-180.0..=360.0).speed(0.05).suffix("°"));
                        if ui.button("Remove").clicked() {
                            remove = Some(i);
                        }
                        ui.end_row();
                    }
                });
                if let Some(i) = remove.filter(|_| d.points.len() > 1) {
                    d.points.remove(i);
                }
                if ui.button("Add station").clicked() {
                    d.points.push(Point { name: format!("station {}", d.points.len() + 1), lat: 38.0, lon: 23.7 });
                }
                hint(ui, "Each station takes the input grid cell nearest to it.");
                return;
            }
            let mut on = d.region.is_some();
            if ui.checkbox(&mut on, "Only a region").changed() {
                d.region = on.then_some([34.0, 42.0, 19.0, 29.0]);
            }
            if let Some(r) = &mut d.region {
                ui.horizontal(|ui| {
                    for (n, x, lim) in [("South", 0, 90.0), ("North", 1, 90.0), ("West", 2, 360.0), ("East", 3, 360.0)] {
                        ui.label(n);
                        ui.add(egui::DragValue::new(&mut r[x]).range(-180.0f64.max(-lim)..=lim).speed(0.25).suffix("°"));
                    }
                });
            }
            let mut on = d.resolution.is_some();
            if ui.checkbox(&mut on, "Choose the output resolution").on_hover_text("Otherwise the grid of the first input is used").changed() {
                d.resolution = on.then_some([0.5, 0.5]);
            }
            if let Some(r) = &mut d.resolution {
                ui.horizontal(|ui| {
                    ui.label("Latitude");
                    ui.add(egui::DragValue::new(&mut r[0]).range(0.01..=45.0).speed(0.01).suffix("°"));
                    ui.label("Longitude");
                    ui.add(egui::DragValue::new(&mut r[1]).range(0.01..=90.0).speed(0.01).suffix("°"));
                });
            }
            hint(ui, "Inputs may have different grids. They are averaged to the output grid with area weights.");
        });
        card(ui, "Computer", |ui| {
            let max = std::thread::available_parallelism().map_or(8, |n| n.get());
            ui.horizontal(|ui| {
                ui.label("Processor cores");
                ui.add(egui::Slider::new(&mut c.threads, 0..=max));
                hint(ui, "0 uses all of them");
            });
        });
    }

    fn meteorology(&mut self, ui: &mut Ui) {
        let Self { config, picker, vars, message, .. } = self;
        let m = &mut config.meteorology;
        let day = config.period.start.clone();
        let mut profile = m.temperature.is_some() || m.specific_humidity.is_some();
        card(ui, "Atmosphere", |ui| {
            #[allow(clippy::collapsible_if)]
            if segments(ui, &mut profile, &[(false, "Column amounts"), (true, "Full profiles")]) {
                if profile {
                    m.temperature = Some(Field::Variable("T".into()));
                    m.specific_humidity = Some(Field::Variable("QV".into()));
                } else {
                    (m.temperature, m.specific_humidity, m.ozone_mmr, m.layer_thickness, m.interface_pressure) = (None, None, None, None, None);
                }
            }
            hint(ui, if profile { "Temperature, humidity and ozone on every layer, from a reanalysis or model. Most accurate, and needed for cloud profiles." } else { "A standard atmosphere for the latitude and season, scaled to these values. Empty boxes keep the standard value." });
            grid(ui, "met", |ui| {
                if path_row(ui, "meteorology", &mut m.path, &day, picker, vars, message) {
                    for f in Meteorology::FIELDS {
                        let column = matches!(*f, "surface_pressure" | "temperature_2m" | "water_vapour" | "ozone" | "humidity_2m");
                        if (m.get(f).is_none() || profile && matches!(*f, "temperature" | "specific_humidity")) && (column != profile || *f == "skin_temperature") {
                            if let Some(x) = known(vars.get("meteorology"), f) {
                                m.set(f, Some(x));
                            }
                        }
                    }
                }
                let v = vars.get("meteorology").cloned().unwrap_or_default();
                if profile {
                    field(ui, "met.t", "Temperature", "K or °C", &mut m.temperature, &v);
                    field(ui, "met.q", "Specific humidity", "kg/kg", &mut m.specific_humidity, &v);
                    field(ui, "met.o3", "Ozone mixing ratio", "kg/kg; empty: standard profile", &mut m.ozone_mmr, &v);
                    field(ui, "met.dp", "Layer thickness", "Pa; model layers (MERRA-2 DELP)", &mut m.layer_thickness, &v);
                    field(ui, "met.pi", "Interface pressure", "Pa; instead of thickness", &mut m.interface_pressure, &v);
                    field(ui, "met.ps", "Surface pressure", "Pa; for data on pressure levels", &mut m.surface_pressure, &v);
                    field(ui, "met.to3", "Scale to total ozone", "Dobson units; optional", &mut m.ozone, &v);
                } else {
                    field(ui, "met.ps", "Surface pressure", "Pa", &mut m.surface_pressure, &v);
                    field(ui, "met.t2", "Temperature at 2 m", "K or °C", &mut m.temperature_2m, &v);
                    field(ui, "met.w", "Water vapour", "kg/m² (mm)", &mut m.water_vapour, &v);
                    field(ui, "met.to3", "Total ozone", "Dobson units", &mut m.ozone, &v);
                }
            });
        });
        card(ui, "For longwave radiation", |ui| {
            let v = vars.get("meteorology").cloned().unwrap_or_default();
            hint(ui, "Used only when longwave variables are saved (Output page). All boxes may stay empty.");
            grid(ui, "metlw", |ui| {
                field(ui, "met.ts", "Surface temperature", "K or °C, of the ground or sea itself; empty: air at 2 m", &mut m.skin_temperature, &v);
                if !profile {
                    field(ui, "met.q2", "Humidity at 2 m", "kg/kg", &mut m.humidity_2m, &v);
                    let mut remove = None;
                    for (i, l) in m.levels.iter_mut().enumerate() {
                        ui.label("Known level");
                        ui.horizontal(|ui| {
                            let mut hpa = l.pressure / 100.0;
                            if ui.add(egui::DragValue::new(&mut hpa).range(1.0..=1050.0).suffix(" hPa")).changed() {
                                l.pressure = hpa * 100.0;
                            }
                            if ui.button("Remove").clicked() {
                                remove = Some(i);
                            }
                        });
                        ui.end_row();
                        field(ui, &format!("lev{i}.t"), "    Temperature", "K or °C", &mut l.temperature, &v);
                        field(ui, &format!("lev{i}.q"), "    Specific humidity", "kg/kg", &mut l.humidity, &v);
                    }
                    if let Some(i) = remove {
                        m.levels.remove(i);
                        ui.data_mut(|d| d.clear());
                    }
                    ui.label("");
                    if ui.button("Add level").on_hover_text("Temperature and humidity at a pressure, for example 850 hPa. They bend the standard profile and make longwave much more accurate.").clicked() {
                        let next = [85_000.0, 50_000.0, 25_000.0].into_iter().find(|p| m.levels.iter().all(|l| l.pressure != *p)).unwrap_or(70_000.0);
                        m.levels.push(Level { pressure: next, temperature: None, humidity: None });
                    }
                    ui.end_row();
                }
            });
        });
        units_note(ui);
    }

    fn clouds(&mut self, ui: &mut Ui) {
        let Self { config, picker, vars, message, .. } = self;
        let day = config.period.start.clone();
        #[derive(PartialEq, Clone)]
        enum K { None, Types, Profile }
        let mut k = match config.clouds { Clouds::None => K::None, Clouds::Types { .. } => K::Types, Clouds::Profile(_) => K::Profile };
        card(ui, "Clouds", |ui| {
            if segments(ui, &mut k, &[(K::None, "No clouds"), (K::Types, "Cloud types"), (K::Profile, "Cloud profiles")]) {
                config.clouds = match k {
                    K::None => Clouds::None,
                    K::Types => Clouds::Types { path: String::new(), types: vec![CloudType::low(), CloudType::mid(), CloudType::high()], optical_depth_is_grid_mean: false },
                    K::Profile => Clouds::Profile(CloudFields::default()),
                };
            }
            hint(ui, match k {
                K::None => "Only clear-sky fluxes.",
                K::Types => "A few types, each with a cover and an optical depth: satellite products, or low, middle and high cloud.",
                K::Profile => "Cloud fraction and water on the layers of the atmosphere, from a reanalysis or model.",
            });
            match &mut config.clouds {
                Clouds::None => {}
                Clouds::Profile(c) => grid(ui, "cloudprofile", |ui| {
                    if path_row(ui, "clouds", &mut c.path, &day, picker, vars, message) {
                        for f in CloudFields::FIELDS {
                            if c.get(f).is_none() {
                                c.set(f, known(vars.get("clouds"), f));
                            }
                        }
                    }
                    let v = vars.get("clouds").cloned().unwrap_or_default();
                    field(ui, "cl.f", "Cloud fraction", "0-1 or %", &mut c.fraction, &v);
                    field(ui, "cl.l", "Liquid water", "kg/kg, grid mean", &mut c.liquid, &v);
                    field(ui, "cl.i", "Ice", "kg/kg, grid mean", &mut c.ice, &v);
                    field(ui, "cl.rl", "Droplet radius", "µm; empty: from water content", &mut c.liquid_radius, &v);
                    field(ui, "cl.ri", "Ice radius", "µm; empty: from ice content and temperature", &mut c.ice_radius, &v);
                    field(ui, "cl.s", "Inhomogeneity", "empty: value on the Physics page", &mut c.inhomogeneity, &v);
                }),
                Clouds::Types { path, optical_depth_is_grid_mean, .. } => {
                    grid(ui, "cloudpath", |ui| {
                        path_row(ui, "clouds", path, &day, picker, vars, message);
                    });
                    ui.checkbox(optical_depth_is_grid_mean, "Optical depths are means over the whole grid box").on_hover_text("They are then divided by the cloud fraction");
                }
            }
        });
        if let Clouds::Types { types, .. } = &mut config.clouds {
            let v = vars.get("clouds").cloned().unwrap_or_default();
            let (mut remove, n) = (None, types.len());
            for (i, t) in types.iter_mut().enumerate() {
                let title = format!("Type {}: {}", i + 1, t.name);
                card(ui, &title, |ui| {
                    grid(ui, &format!("type{i}"), |ui| {
                        ui.label("Name");
                        ui.horizontal(|ui| {
                            ui.add(TextEdit::singleline(&mut t.name).desired_width(210.0).margin(Margin::symmetric(8, 5)));
                            segments(ui, &mut t.ice, &[(false, "Liquid"), (true, "Ice")]);
                            if n > 1 && ui.button("Remove type").clicked() {
                                remove = Some(i);
                            }
                        });
                        ui.end_row();
                        let id = |s: &str| format!("ty{i}.{s}");
                        required(ui, &id("f"), "Cloud fraction", "0-1 or %", &mut t.fraction, 0.0, &v);
                        required(ui, &id("t"), "Optical depth", "at 0.6 µm, inside the cloud", &mut t.optical_depth, 0.0, &v);
                        required(ui, &id("r"), "Effective radius", "µm", &mut t.radius, if t.ice { 30.0 } else { 10.0 }, &v);
                        required(ui, &id("p"), "Top pressure", "Pa", &mut t.top_pressure, 80_000.0, &v);
                        required(ui, &id("b"), "Base pressure", "Pa", &mut t.base_pressure, 90_000.0, &v);
                        field(ui, &id("s"), "Inhomogeneity", "0 uniform, about 0.75 typical; optional", &mut t.inhomogeneity, &v);
                        field(ui, &id("n"), "Optical depth at night", "for longwave, where the file has none in the dark; optional", &mut t.night_optical_depth, &v);
                    });
                });
            }
            if let Some(i) = remove {
                types.remove(i);
                ui.data_mut(|d| d.clear());
            }
            if ui.button("Add cloud type").clicked() {
                types.push(CloudType { name: format!("type {}", n + 1), ..CloudType::low() });
            }
        }
    }

    fn aerosol(&mut self, ui: &mut Ui) {
        let Self { config, picker, vars, message, .. } = self;
        let day = config.period.start.clone();
        #[derive(PartialEq, Clone)]
        enum K { None, Column, Merra }
        let mut k = match config.aerosol { AerosolConfig::None => K::None, AerosolConfig::Column(_) => K::Column, AerosolConfig::Merra2 { .. } => K::Merra };
        card(ui, "Aerosol", |ui| {
            if segments(ui, &mut k, &[(K::None, "No aerosol"), (K::Column, "Column properties"), (K::Merra, "MERRA-2 species")]) {
                config.aerosol = match k {
                    K::None => AerosolConfig::None,
                    K::Column => AerosolConfig::Column(AerosolFields { aod: Some(Field::Value(0.1)), ssa: Some(Field::Value(0.95)), asymmetry: Some(Field::Value(0.7)), angstrom: Some(Field::Value(1.3)), ..Default::default() }),
                    K::Merra => AerosolConfig::Merra2 { path: String::new() },
                };
            }
            match &mut config.aerosol {
                AerosolConfig::None => hint(ui, "Gases, and clouds if given, only."),
                AerosolConfig::Merra2 { path } => {
                    hint(ui, "Mixing ratios DU001 to DU005, SS001 to SS005, SO4, BCPHILIC, BCPHOBIC, OCPHILIC and OCPHOBIC on the same layers as the atmosphere. Humid growth is included.");
                    grid(ui, "aermerra", |ui| {
                        path_row(ui, "aerosol", path, &day, picker, vars, message);
                    });
                }
                AerosolConfig::Column(a) => {
                    hint(ui, "Values at 0.55 µm.");
                    grid(ui, "aer", |ui| {
                        if path_row(ui, "aerosol", &mut a.path, &day, picker, vars, message) {
                            for f in AerosolFields::FIELDS {
                                if let Some(x) = known(vars.get("aerosol"), f) {
                                    a.set(f, Some(x));
                                }
                            }
                            if a.scattering_aod.is_some() {
                                a.ssa = None;
                            }
                        }
                        let v = vars.get("aerosol").cloned().unwrap_or_default();
                        field(ui, "a.t", "Optical depth", "extinction", &mut a.aod, &v);
                        field(ui, "a.w", "Single-scattering albedo", "0-1; or give the next one", &mut a.ssa, &v);
                        field(ui, "a.s", "Scattering optical depth", "instead of the albedo", &mut a.scattering_aod, &v);
                        field(ui, "a.g", "Asymmetry parameter", "about 0.7", &mut a.asymmetry, &v);
                        field(ui, "a.a", "Ångström exponent", "0 dust to 2 smoke", &mut a.angstrom, &v);
                        field(ui, "a.h", "Scale height", "m; empty: 2000", &mut a.scale_height, &v);
                        ui.label("");
                        hint(ui, "For longwave radiation: the parts of the optical depth by type. Dust matters most.");
                        ui.end_row();
                        field(ui, "a.du", "Dust optical depth", "", &mut a.dust_aod, &v);
                        field(ui, "a.dm", "Dust mass", "kg/m²; gives the particle size; optional", &mut a.dust_mass, &v);
                        field(ui, "a.ss", "Sea salt optical depth", "", &mut a.sea_salt_aod, &v);
                        field(ui, "a.su", "Sulfate optical depth", "", &mut a.sulfate_aod, &v);
                        field(ui, "a.oc", "Organic carbon optical depth", "", &mut a.organic_carbon_aod, &v);
                        field(ui, "a.bc", "Black carbon optical depth", "", &mut a.black_carbon_aod, &v);
                    });
                }
            }
        });
    }

    fn surface(&mut self, ui: &mut Ui) {
        let Self { config, picker, vars, message, .. } = self;
        let s = &mut config.surface;
        let day = config.period.start.clone();
        let mut two = s.albedo.is_none();
        card(ui, "Surface", |ui| {
            if segments(ui, &mut two, &[(false, "One value"), (true, "Visible and near-infrared")]) {
                if two {
                    *s = SurfaceFields { path: s.path.clone(), vis_diffuse: Some(Field::Value(0.08)), nir_diffuse: Some(Field::Value(0.28)), ocean_fraction: s.ocean_fraction.clone(), emissivity: s.emissivity.clone(), ..Default::default() };
                } else {
                    *s = SurfaceFields { path: s.path.clone(), albedo: Some(Field::Value(0.2)), ocean_fraction: s.ocean_fraction.clone(), emissivity: s.emissivity.clone(), ..Default::default() };
                }
            }
            hint(ui, if two { "Split at 0.7 µm. Direct and diffuse light may differ; an empty box takes the value of the other." } else { "Broadband albedo. Two bands are more accurate over vegetation and snow." });
            grid(ui, "surf", |ui| {
                if path_row(ui, "surface", &mut s.path, &day, picker, vars, message) {
                    for f in SurfaceFields::FIELDS {
                        if ((*f == "albedo") != two || *f == "emissivity") && *f != "ocean_fraction" {
                            if let Some(x) = known(vars.get("surface"), f) {
                                s.set(f, Some(x));
                            }
                        }
                    }
                }
                let v = vars.get("surface").cloned().unwrap_or_default();
                if two {
                    field(ui, "s.vd", "Visible, direct", "0-1 or %", &mut s.vis_direct, &v);
                    field(ui, "s.vf", "Visible, diffuse", "0-1 or %", &mut s.vis_diffuse, &v);
                    field(ui, "s.nd", "Near-infrared, direct", "0-1 or %", &mut s.nir_direct, &v);
                    field(ui, "s.nf", "Near-infrared, diffuse", "0-1 or %", &mut s.nir_diffuse, &v);
                } else {
                    let mut a = s.albedo.clone().unwrap_or(Field::Value(0.2));
                    required(ui, "s.a", "Albedo", "0-1 or %", &mut a, 0.2, &v);
                    s.albedo = Some(a);
                }
                field(ui, "s.o", "Open water fraction", "only if the albedo is for land", &mut s.ocean_fraction, &v);
                field(ui, "s.e", "Longwave emissivity", "empty: 0.98", &mut s.emissivity, &v);
            });
        });
        units_note(ui);
    }

    fn output(&mut self, ui: &mut Ui) {
        let Self { config, picker, .. } = self;
        let effect = config.physics.aerosol_effect;
        let o = &mut config.output;
        card(ui, "Output file", |ui| {
            grid(ui, "out", |ui| {
                ui.label("netCDF file");
                ui.horizontal(|ui| {
                    ui.add(TextEdit::singleline(&mut o.path).desired_width((ui.available_width() - 100.0).max(240.0)).margin(Margin::symmetric(8, 5)));
                    if ui.button("Browse").clicked() {
                        picker.start("output", Pick::Save("nc"), "aktina.nc");
                    }
                });
                ui.end_row();
                ui.label("");
                hint(ui, "{yyyy}, {mm} and {dd} in the name start a new file for every year, month or day.");
                ui.end_row();
                ui.label("Save");
                segments(ui, &mut o.frequency, &[(Frequency::Step, "Every step"), (Frequency::Day, "Daily means"), (Frequency::Month, "Monthly means")]);
                ui.end_row();
                ui.label("Compression");
                ui.add(egui::Slider::new(&mut o.compression, 0..=9));
                ui.end_row();
                ui.label("Existing files");
                ui.checkbox(&mut o.overwrite, "Replace");
                ui.end_row();
            });
        });
        type Group = (&'static str, fn(&Var) -> bool);
        let groups: [Group; 4] = [
            ("Solar radiation", |v| v.solar && !v.thermal && v.units != "1"),
            ("Longwave radiation", |v| v.thermal && !v.solar),
            ("Solar and longwave together", |v| v.thermal && v.solar),
            ("Clouds, aerosol, daylight", |v| v.units == "1"),
        ];
        for (title, member) in groups {
            card(ui, title, |ui| {
                let list: Vec<&Var> = VARIABLES.iter().filter(|v| member(v)).collect();
                if title == "Longwave radiation" {
                    hint(ui, "Computed when any longwave variable is chosen, at night too. Without them a run is about twice as fast.");
                }
                ui.columns(2, |cols| {
                    let half = list.len().div_ceil(2);
                    for (i, v) in list.iter().enumerate() {
                        let ui = &mut cols[usize::from(i >= half)];
                        let mut on = o.variables.iter().any(|x| x == v.name);
                        let ok = !v.needs_aerosol_free || effect;
                        if !ok && on {
                            o.variables.retain(|x| x != v.name);
                            on = false;
                        }
                        let r = ui.add_enabled(ok, egui::Checkbox::new(&mut on, v.long_name)).on_hover_text(format!("{} [{}]", v.name, v.units)).on_disabled_hover_text("Switch on the aerosol effect on the Physics page first");
                        if r.changed() {
                            if on {
                                o.variables.push(v.name.into());
                                o.variables.sort_by_key(|x| VARIABLES.iter().position(|v| v.name == x));
                            } else {
                                o.variables.retain(|x| x != v.name);
                            }
                        }
                    }
                });
            });
        }
    }

    fn json_page(&mut self, ui: &mut Ui) {
        card(ui, "Configuration as JSON", |ui| {
            hint(ui, "The same settings as a file. Edit here and press Apply, or save it and run: aktina run FILE.json");
            ui.horizontal(|ui| {
                if ui.button("Apply").clicked() {
                    match serde_json::from_str::<Config>(&self.json) {
                        Ok(c) => {
                            self.set(c);
                            self.message = Message::Good("Applied".into());
                        }
                        Err(e) => self.message = Message::Bad(format!("JSON: {e}")),
                    }
                }
                if ui.button("Undo changes").clicked() {
                    self.json = self.config.to_json();
                }
                if ui.button("Copy").clicked() {
                    ui.ctx().copy_text(self.json.clone());
                }
            });
            ui.add(TextEdit::multiline(&mut self.json).code_editor().desired_width(f32::INFINITY).desired_rows(30));
        });
    }

    fn launch_dialog(&mut self, ctx: &egui::Context, p: &Palette) {
        let Some(l) = &mut self.launch else { return };
        let mut close = false;
        let mut start = false;
        let running = !l.config.is_empty();
        let r = egui::Modal::new(egui::Id::unique("launch")).frame(egui::Frame::new().fill(p.card).corner_radius(10).inner_margin(20)).show(ctx, |ui| {
            ui.set_width(760.0_f32.min(ui.ctx().content_rect().width() - 80.0));
            ui.heading(if running { "Start the run" } else { "Inputs" });
            egui::Frame::new().fill(p.page).corner_radius(6).inner_margin(10).show(ui, |ui| {
                egui::ScrollArea::both().max_height(260.0).auto_shrink([false, true]).show(ui, |ui| ui.add(egui::Label::new(RichText::new(l.report.trim_end()).monospace().size(12.0)).extend()));
            });
            if running {
                grid(ui, "launch", |ui| {
                    ui.label("Configuration");
                    ui.add(TextEdit::singleline(&mut l.config).desired_width(f32::INFINITY).margin(Margin::symmetric(8, 5)));
                    ui.end_row();
                    ui.label("Log");
                    ui.add(TextEdit::singleline(&mut l.log).desired_width(f32::INFINITY).margin(Margin::symmetric(8, 5)));
                    ui.end_row();
                });
                hint(ui, "The run continues when this window or the terminal closes. The same command for a shell:");
                let cmd = launch::command_line(&l.config, &l.log);
                ui.horizontal(|ui| {
                    if ui.button("Copy").clicked() {
                        ui.ctx().copy_text(cmd.clone());
                    }
                    ui.add(egui::Label::new(RichText::new(&cmd).monospace().size(12.0)).truncate()).on_hover_text(&cmd);
                });
                ui.checkbox(&mut l.close, "Close this window after starting");
            }
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                if running {
                    start = primary(ui, true, "Start").clicked();
                }
                close = ui.add(egui::Button::new(if running { "Cancel" } else { "Close" }).min_size(egui::vec2(0.0, 32.0))).clicked();
            });
        });
        if start {
            let res = self.config.save(&l.config).and_then(|()| launch::detached(&l.config, &l.log));
            match res {
                Ok(pid) => {
                    println!("process {pid} started, progress in {}", l.log);
                    self.message = Message::Good(format!("Process {pid} started. Progress: tail -f {}", l.log));
                    self.file = l.config.clone();
                    if l.close {
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                }
                Err(e) => self.message = Message::Bad(e),
            }
            self.launch = None;
        } else if close || r.should_close() {
            self.launch = None;
        }
    }
}

fn units_note(ui: &mut Ui) {
    hint(ui, "Units are read from the files and converted (hPa, %, g/kg, kg/m² of ozone and others). \"Check inputs\" lists what was converted.");
}

/// Physics options, shared with the quick case.
pub fn physics(ui: &mut Ui, c: &mut Physics, profile: bool) {
    card(ui, "Clouds", |ui| {
        grid(ui, "phcloud", |ui| {
            ui.label("Overlap of cloud types");
            ui.vertical(|ui| {
                segments(ui, &mut c.overlap, &[("exclusive".to_string(), "Exclusive"), ("random".to_string(), "Random"), ("maximum".to_string(), "Maximum")]);
                hint(ui, match c.overlap.as_str() {
                    "exclusive" => "Types never overlap and their fractions add up. For satellite types, where each pixel has one type.",
                    "random" => "Usual for low, middle and high cloud of a reanalysis.",
                    _ => "The smallest total cover.",
                });
            });
            ui.end_row();
            if profile {
                ui.label("Overlap of profiles");
                ui.vertical(|ui| {
                    let mut auto = c.decorrelation_length.is_none();
                    if segments(ui, &mut auto, &[(true, "By latitude"), (false, "Fixed length")]) {
                        c.decorrelation_length = (!auto).then_some(2000.0);
                    }
                    if let Some(d) = &mut c.decorrelation_length {
                        ui.add(egui::DragValue::new(d).range(0.0..=20_000.0).speed(20).suffix(" m"));
                    }
                    hint(ui, "Exponential-random overlap with a decorrelation length.");
                });
                ui.end_row();
                ui.label("Inhomogeneity");
                ui.horizontal(|ui| {
                    ui.add(egui::Slider::new(&mut c.cloud_inhomogeneity, 0.0..=3.0));
                    hint(ui, "relative spread of cloud water, 0.75 on global average");
                });
                ui.end_row();
                ui.label("Droplets per cm³");
                ui.horizontal(|ui| {
                    ui.label("land");
                    ui.add(egui::DragValue::new(&mut c.droplet_number[0]).range(1.0..=5000.0));
                    ui.label("ocean");
                    ui.add(egui::DragValue::new(&mut c.droplet_number[1]).range(1.0..=5000.0));
                });
                ui.end_row();
            }
        });
    });
    card(ui, "Sun", |ui| {
        grid(ui, "phsun", |ui| {
            ui.label("Solar constant");
            ui.add(egui::DragValue::new(&mut c.solar_constant).range(1000.0..=1700.0).speed(0.1).suffix(" W/m²"));
            ui.end_row();
            ui.label("Solar angles per step");
            ui.horizontal(|ui| {
                let mut auto = c.solar_angles.is_none();
                if segments(ui, &mut auto, &[(true, "Automatic"), (false, "Choose")]) {
                    c.solar_angles = (!auto).then_some(5);
                }
                if let Some(n) = &mut c.solar_angles {
                    ui.add(egui::Slider::new(n, 1..=12));
                } else {
                    hint(ui, "2 for steps up to 3 hours, 5 for longer ones");
                }
            });
            ui.end_row();
            ui.label("Low sun");
            ui.checkbox(&mut c.earth_curvature, "Account for the curvature of the Earth");
            ui.end_row();
            ui.label("Sun time");
            ui.checkbox(&mut c.equation_of_time, "Real sun time (switch off only to compare with MERRA-2)");
            ui.end_row();
        });
    });
    card(ui, "Method", |ui| {
        grid(ui, "phmethod", |ui| {
            ui.label("Solar solver");
            ui.horizontal(|ui| {
                segments(ui, &mut c.streams, &[(4, "4 streams"), (2, "2 streams")]);
                hint(ui, "4: within 1.5 % of exact at any sun height; 2: up to 12 %");
            });
            ui.end_row();
            ui.label("Gas tables");
            ui.horizontal(|ui| {
                segments(ui, &mut c.gas_tables, &[("ecckd".to_string(), "ecCKD"), ("rrtmgp".to_string(), "RRTMGP")]);
                hint(ui, "ecCKD: faster and closer to line-by-line");
            });
            ui.end_row();
        });
    });
    card(ui, "Longwave", |ui| {
        grid(ui, "phlw", |ui| {
            ui.label("Angles");
            ui.horizontal(|ui| {
                ui.add(egui::Slider::new(&mut c.thermal_angles, 1..=4));
                hint(ui, "2 is within 0.5 W/m² of exact; more is slower");
            });
            ui.end_row();
        });
    });
    card(ui, "Aerosol", |ui| {
        ui.checkbox(&mut c.aerosol_effect, "Also compute without aerosol, for the aerosol radiative effect");
        hint(ui, "Takes about twice as long.");
    });
    card(ui, "Gases and time", |ui| {
        grid(ui, "phgas", |ui| {
            for (n, x, s) in [("Carbon dioxide", &mut c.co2_ppm, 1.0), ("Methane", &mut c.ch4_ppm, 0.01), ("Nitrous oxide", &mut c.n2o_ppm, 0.001)] {
                ui.label(n);
                ui.add(egui::DragValue::new(x).range(0.0..=100_000.0).speed(s).suffix(" ppm"));
                ui.end_row();
            }
            ui.label("Between input times");
            segments(ui, &mut c.time_interpolation, &[("linear".to_string(), "Interpolate"), ("nearest".to_string(), "Take the nearest")]);
            ui.end_row();
        });
    });
}
