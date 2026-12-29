//! Shared controls.

use super::palette;
use crate::config::{Detailed, Field, Opt};
use eframe::egui::{self, Button, Color32, Margin, Response, RichText, Stroke, TextEdit, Ui};
use std::sync::mpsc::{channel, Receiver};

pub fn tab(ui: &mut Ui, on: bool, text: &str) -> bool {
    let p = palette(ui);
    let t = RichText::new(text).size(15.5).color(if on { p.accent } else { p.muted });
    let r = ui.add(Button::new(if on { t.strong() } else { t }).frame(false));
    if on {
        let b = r.rect;
        ui.painter().hline(b.x_range(), b.bottom() + 3.0, Stroke::new(2.5, p.accent));
    }
    r.clicked()
}

pub fn primary(ui: &mut Ui, enabled: bool, text: &str) -> Response {
    let p = palette(ui);
    ui.add_enabled(enabled, Button::new(RichText::new(text).color(Color32::WHITE).strong()).fill(p.accent).stroke(Stroke::NONE).min_size(egui::vec2(0.0, 32.0)))
}

pub fn card<R>(ui: &mut Ui, title: &str, body: impl FnOnce(&mut Ui) -> R) -> R {
    let p = palette(ui);
    let r = egui::Frame::new()
        .fill(p.card)
        .stroke(Stroke::new(1.0, p.line))
        .corner_radius(10)
        .inner_margin(Margin::same(16))
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            if !title.is_empty() {
                ui.label(RichText::new(title).size(16.0).strong());
                ui.add_space(4.0);
            }
            body(ui)
        })
        .inner;
    ui.add_space(4.0);
    r
}

pub fn hint(ui: &mut Ui, text: &str) {
    let p = palette(ui);
    ui.label(RichText::new(text).small().color(p.muted));
}

/// A row of mutually exclusive options.
pub fn segments<T: PartialEq + Clone>(ui: &mut Ui, value: &mut T, options: &[(T, &str)]) -> bool {
    let p = palette(ui);
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        for (v, n) in options {
            let on = value == v;
            let t = RichText::new(*n).color(if on { Color32::WHITE } else { p.text });
            if ui.add(Button::new(t).fill(if on { p.accent } else { p.card })).clicked() && !on {
                *value = v.clone();
                changed = true;
            }
        }
    });
    changed
}

/// The 24 hours of a day; an empty list means all of them.
pub fn hours(ui: &mut Ui, h: &mut Vec<u32>) {
    let p = palette(ui);
    ui.horizontal(|ui| {
        for (n, v) in [("All", vec![]), ("4 to 18", (4..=18).collect::<Vec<u32>>()), ("Noon", vec![11, 12])] {
            if ui.small_button(n).clicked() {
                *h = v;
            }
        }
    });
    hint(ui, "UTC. Click hours to pick them; none picked means all.");
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = egui::vec2(4.0, 4.0);
        for i in 0..24u32 {
            let on = h.is_empty() || h.contains(&i);
            let picked = h.contains(&i);
            let (fill, text) = if picked { (p.accent, Color32::WHITE) } else if on { (p.tint, p.text) } else { (p.card, p.muted) };
            if ui.add(Button::new(RichText::new(format!("{i:02}")).color(text)).fill(fill).min_size(egui::vec2(34.0, 26.0))).clicked() {
                if picked {
                    h.retain(|x| *x != i);
                } else {
                    h.push(i);
                    h.sort_unstable();
                }
            }
        }
    });
}

/// Year, month and day. Always leaves a valid date.
pub fn date(ui: &mut Ui, id: &str, s: &mut String) {
    use crate::time;
    let t = time::parse_day(s).unwrap_or_else(|_| time::unix(2020, 7, 1));
    let (mut y, mut m, mut d) = time::civil(t);
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 4.0;
        let last = |y, m| ((time::next_month(time::unix(y, m, 1)) - time::unix(y, m, 1)) / time::DAY) as u32;
        let end = last(y, m);
        ui.add(egui::DragValue::new(&mut d).range(1..=end)).on_hover_text("Day: drag, or click to type");
        const M: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
        egui::ComboBox::from_id_salt(id).width(64.0).selected_text(M[m as usize - 1]).show_ui(ui, |ui| {
            for (i, n) in M.iter().enumerate() {
                ui.selectable_value(&mut m, i as u32 + 1, *n);
            }
        });
        ui.add(egui::DragValue::new(&mut y).range(1900..=2100).speed(0.1)).on_hover_text("Year: drag, or click to type");
        *s = time::iso(time::unix(y, m, d.min(last(y, m))))[..10].to_string();
    });
}

/// Files being chosen in a system dialog, which runs beside the interface.
#[derive(Default)]
pub struct Picker(Option<(String, Receiver<Option<String>>)>);

#[derive(Clone, Copy)]
pub enum Pick {
    Open(&'static str),
    Save(&'static str),
}

impl Picker {
    pub fn start(&mut self, id: &str, what: Pick, name: &str) {
        let (tx, rx) = channel();
        let name = name.to_string();
        let job = move || {
            let d = rfd::FileDialog::new();
            let p = match what {
                Pick::Open("json") => d.add_filter("JSON", &["json"]).pick_file(),
                Pick::Open(_) => d.pick_file(),
                Pick::Save(e) => d.add_filter(e, &[e]).set_file_name(&name).save_file(),
            };
            let _ = tx.send(p.map(|p| p.to_string_lossy().into_owned()));
        };
        // macOS only allows dialogs on the main thread.
        if cfg!(target_os = "macos") {
            job();
        } else {
            std::thread::spawn(job);
        }
        self.0 = Some((id.to_string(), rx));
    }

    /// The chosen file and what it is for, once.
    pub fn done(&mut self, ctx: &egui::Context) -> Option<(String, String)> {
        let (id, rx) = self.0.as_ref()?;
        match rx.try_recv() {
            Ok(r) => {
                let id = id.clone();
                self.0 = None;
                r.map(|p| (id, p))
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {
                ctx.request_repaint_after(std::time::Duration::from_millis(150));
                None
            }
            Err(_) => {
                self.0 = None;
                None
            }
        }
    }
}

/// Replace the date in a file name by tokens, so that one example stands for the whole data set.
pub fn tokenise(path: &str) -> String {
    let (dir, name) = path.rsplit_once('/').map_or(("", path), |(d, n)| (d, n));
    let b = name.as_bytes();
    let digits = |i: usize, n: usize| i + n <= b.len() && b[i..i + n].iter().all(u8::is_ascii_digit) && (i == 0 || !b[i - 1].is_ascii_digit()) && (i + n == b.len() || !b[i + n].is_ascii_digit());
    let num = |i: usize, n: usize| name[i..i + n].parse::<u32>().unwrap_or(0);
    let year = |i: usize| (1900..2100).contains(&num(i, 4));
    let mut out = name.to_string();
    for i in 0..b.len() {
        if digits(i, 8) && year(i) && (1..=12).contains(&num(i + 4, 2)) && (1..=31).contains(&num(i + 6, 2)) {
            out = format!("{}{{yyyy}}{{mm}}{{dd}}{}", &name[..i], &name[i + 8..]);
            break;
        }
        if digits(i, 6) && year(i) && (1..=12).contains(&num(i + 4, 2)) {
            out = format!("{}{{yyyy}}{{mm}}{}", &name[..i], &name[i + 6..]);
            break;
        }
        if digits(i, 4) && year(i) {
            out = format!("{}{{yyyy}}{}", &name[..i], &name[i + 4..]);
            break;
        }
    }
    if path.contains('/') { format!("{dir}/{out}") } else { out }
}

#[derive(Clone, Default)]
struct Edit {
    seen: Opt,
    source: String,
    path: String,
    scale: f64,
    offset: f64,
    open: bool,
}

/// Variables found in a file: name, dimensions, units, long name.
pub type Variables = Vec<(String, String, String, String)>;

/// Editor of one quantity: a number, or the name of a variable. Must be called inside a two-column grid.
pub fn field(ui: &mut Ui, id: &str, label: &str, help: &str, f: &mut Opt, vars: &Variables) {
    let key = egui::Id::unique(("field", id));
    let mut e: Edit = ui.data_mut(|d| d.get_temp(key)).unwrap_or_default();
    if e.seen != *f || e.scale == 0.0 && e.source.is_empty() {
        // Changed from outside (a file was loaded): show the new value.
        let open = e.open;
        e = match f {
            None => Edit { scale: 1.0, ..Default::default() },
            Some(Field::Value(x)) => Edit { source: x.to_string(), scale: 1.0, ..Default::default() },
            Some(Field::Variable(s)) => Edit { source: s.clone(), scale: 1.0, ..Default::default() },
            Some(Field::Detailed(d)) => Edit { source: d.var.clone(), path: d.path.clone().unwrap_or_default(), scale: d.scale, offset: d.offset, ..Default::default() },
        };
        e.open = open;
    }
    ui.label(label).on_hover_text(help);
    ui.vertical(|ui| {
        ui.horizontal(|ui| {
            ui.add(TextEdit::singleline(&mut e.source).desired_width(210.0).margin(Margin::symmetric(8, 5)).hint_text("variable or number"));
            if !vars.is_empty() {
                ui.menu_button("Pick", |ui| {
                    egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                        for (n, d, u, l) in vars {
                            if ui.button(format!("{n}   {}", if u.is_empty() { d.clone() } else { format!("[{u}]  {d}") })).on_hover_text(l).clicked() {
                                e.source = n.clone();
                                ui.close();
                            }
                        }
                    });
                });
            }
            let special = !e.path.is_empty() || e.scale != 1.0 || e.offset != 0.0;
            if ui.add(Button::new(if special { "More *" } else { "More" }).selected(e.open)).on_hover_text("Conversion, or another file for this variable").clicked() {
                e.open = !e.open;
            }
            hint(ui, help);
        });
        if e.open {
            ui.horizontal(|ui| {
                ui.label("times");
                ui.add(egui::DragValue::new(&mut e.scale).speed(0.01));
                ui.label("plus");
                ui.add(egui::DragValue::new(&mut e.offset).speed(0.01));
                ui.label("file");
                ui.add(TextEdit::singleline(&mut e.path).desired_width(320.0).margin(Margin::symmetric(8, 5)).hint_text("same as the section"));
            });
        }
    });
    ui.end_row();
    let s = e.source.trim();
    let new = if s.is_empty() {
        None
    } else if let Ok(x) = s.parse::<f64>() {
        Some(Field::Value(x))
    } else if e.path.trim().is_empty() && e.scale == 1.0 && e.offset == 0.0 {
        Some(Field::Variable(s.into()))
    } else {
        Some(Field::Detailed(Detailed { var: s.into(), path: Some(e.path.trim().to_string()).filter(|p| !p.is_empty()), scale: e.scale, offset: e.offset }))
    };
    *f = new;
    e.seen = f.clone();
    ui.data_mut(|d| d.insert_temp(key, e));
}

/// The same for a quantity that must have a value; an empty box keeps `default`.
pub fn required(ui: &mut Ui, id: &str, label: &str, help: &str, f: &mut Field, default: f64, vars: &Variables) {
    let mut o = Some(f.clone());
    field(ui, id, label, help, &mut o, vars);
    // While the box is empty the configuration holds the default, but the box stays empty.
    let empty = o.is_none();
    *f = o.unwrap_or(Field::Value(default));
    if empty {
        let key = egui::Id::unique(("field", id));
        let seen = Some(f.clone());
        ui.data_mut(|d| {
            let mut e: Edit = d.get_temp(key).unwrap_or_default();
            e.seen = seen;
            d.insert_temp(key, e);
        });
    }
}

#[cfg(test)]
mod tests {
    use super::tokenise;
    #[test]
    fn dates_in_names_become_tokens() {
        assert_eq!(tokenise("/d/MERRA2_400.tavg1_2d_slv_Nx.20200701.nc4"), "/d/MERRA2_400.tavg1_2d_slv_Nx.{yyyy}{mm}{dd}.nc4");
        assert_eq!(tokenise("era5_202007.nc"), "era5_{yyyy}{mm}.nc");
        assert_eq!(tokenise("/x2020/clim.nc"), "/x2020/clim.nc");
        assert_eq!(tokenise("cloud-2019.nc"), "cloud-{yyyy}.nc");
    }
}
