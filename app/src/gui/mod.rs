//! The desktop interface: set up and launch a full run, or compute a quick case.

mod case_tab;
mod run_tab;
mod widgets;

use eframe::egui::{self, Color32, CornerRadius, FontId, Margin, RichText, Stroke, TextStyle, Theme, Visuals};

/// Colours that differ between the light and the dark theme.
pub struct Palette {
    pub page: Color32,
    pub card: Color32,
    pub line: Color32,
    pub text: Color32,
    pub muted: Color32,
    pub accent: Color32,
    pub tint: Color32,
    pub good: Color32,
    pub bad: Color32,
    /// Chart series: all-sky, direct, clear sky, top of atmosphere, longwave down, longwave to space.
    pub series: [Color32; 6],
}

const fn rgb(x: u32) -> Color32 {
    Color32::from_rgb((x >> 16) as u8, (x >> 8) as u8, x as u8)
}

pub const LIGHT: Palette = Palette {
    page: rgb(0xF5F6F8), card: rgb(0xFFFFFF), line: rgb(0xD9DDE3), text: rgb(0x1B2430), muted: rgb(0x5D6878),
    accent: rgb(0x0E5A8A), tint: rgb(0xE3EEF6), good: rgb(0x1D7A46), bad: rgb(0xB3261E),
    series: [rgb(0xD9730D), rgb(0x0E5A8A), rgb(0x3E8E5A), rgb(0x7A8594), rgb(0xB8324F), rgb(0x7B4FB0)],
};
pub const DARK: Palette = Palette {
    page: rgb(0x14181E), card: rgb(0x1C222A), line: rgb(0x343D49), text: rgb(0xE7EBF0), muted: rgb(0x9AA6B5),
    accent: rgb(0x2F7FB5), tint: rgb(0x223544), good: rgb(0x5CC98A), bad: rgb(0xFF8A80),
    series: [rgb(0xF29A45), rgb(0x5FB0E5), rgb(0x6CC48C), rgb(0x9AA6B5), rgb(0xF0708A), rgb(0xB794F0)],
};

pub fn palette(ui: &egui::Ui) -> &'static Palette {
    if ui.visuals().dark_mode { &DARK } else { &LIGHT }
}

fn visuals(p: &Palette, base: Visuals) -> Visuals {
    let mut v = base;
    let r = CornerRadius::same(6);
    v.panel_fill = p.page;
    v.window_fill = p.card;
    v.extreme_bg_color = p.card;
    v.faint_bg_color = p.page;
    v.slider_trailing_fill = true;
    v.window_stroke = Stroke::new(1.0, p.line);
    v.window_corner_radius = CornerRadius::same(10);
    v.override_text_color = None;
    v.selection.bg_fill = p.accent;
    v.selection.stroke = Stroke::new(1.0, Color32::WHITE);
    v.hyperlink_color = p.accent;
    let w = &mut v.widgets;
    for x in [&mut w.noninteractive, &mut w.inactive, &mut w.hovered, &mut w.active, &mut w.open] {
        x.corner_radius = r;
        x.fg_stroke = Stroke::new(1.0, p.text);
        x.expansion = 0.0;
    }
    w.noninteractive.bg_stroke = Stroke::new(1.0, p.line);
    w.inactive.bg_fill = p.line; // slider rails and check boxes
    w.inactive.weak_bg_fill = p.card;
    w.inactive.bg_stroke = Stroke::new(1.0, p.line);
    w.hovered.bg_fill = p.tint;
    w.hovered.weak_bg_fill = p.tint;
    w.hovered.bg_stroke = Stroke::new(1.0, p.accent);
    w.active.bg_fill = p.tint;
    w.active.weak_bg_fill = p.tint;
    w.active.bg_stroke = Stroke::new(1.5, p.accent);
    w.open.bg_fill = p.tint;
    w.open.weak_bg_fill = p.tint;
    w.open.bg_stroke = Stroke::new(1.0, p.accent);
    v
}

fn style(ctx: &egui::Context) {
    ctx.set_visuals_of(Theme::Light, visuals(&LIGHT, Visuals::light()));
    ctx.set_visuals_of(Theme::Dark, visuals(&DARK, Visuals::dark()));
    ctx.all_styles_mut(|s| {
        s.text_styles = [
            (TextStyle::Small, FontId::proportional(12.0)),
            (TextStyle::Body, FontId::proportional(14.5)),
            (TextStyle::Button, FontId::proportional(14.5)),
            (TextStyle::Heading, FontId::proportional(20.0)),
            (TextStyle::Monospace, FontId::monospace(13.0)),
        ]
        .into();
        s.spacing.item_spacing = egui::vec2(8.0, 8.0);
        s.spacing.button_padding = egui::vec2(10.0, 5.0);
        s.spacing.interact_size.y = 28.0;
        s.spacing.window_margin = Margin::same(18);
    });
}

#[derive(PartialEq, Clone, Copy)]
enum Tab {
    Run,
    Case,
}

struct App {
    tab: Tab,
    run: run_tab::RunTab,
    case: case_tab::CaseTab,
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _: &mut eframe::Frame) {
        let p = palette(ui);
        egui::Panel::top("top").frame(egui::Frame::new().fill(p.card).inner_margin(Margin::symmetric(18, 10)).stroke(Stroke::new(1.0, p.line))).show(ui, |ui| {
            ui.horizontal(|ui| {
                let (r, _) = ui.allocate_exact_size(egui::vec2(26.0, 26.0), egui::Sense::hover());
                let sun = p.series[0];
                ui.painter().circle_filled(r.center(), 6.0, sun);
                for i in 0..8 {
                    let d = egui::Vec2::angled(i as f32 * std::f32::consts::TAU / 8.0);
                    ui.painter().line_segment([r.center() + d * 8.5, r.center() + d * 12.0], Stroke::new(1.8, sun));
                }
                ui.label(RichText::new("aktina").size(20.0).strong());
                ui.add_space(18.0);
                ui.spacing_mut().item_spacing.x = 16.0;
                for (t, n) in [(Tab::Run, "Full run"), (Tab::Case, "Quick case")] {
                    if widgets::tab(ui, self.tab == t, n) {
                        self.tab = t;
                    }
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let dark = ui.visuals().dark_mode;
                    if ui.button(if dark { "Light" } else { "Dark" }).on_hover_text("Switch the colours").clicked() {
                        ui.ctx().set_theme(if dark { Theme::Light } else { Theme::Dark });
                    }
                    ui.label(RichText::new(concat!("version ", env!("CARGO_PKG_VERSION"))).small().color(p.muted));
                });
            });
        });
        match self.tab {
            Tab::Run => self.run.ui(ui),
            Tab::Case => self.case.ui(ui),
        }
    }
}

pub fn open() -> Result<(), String> {
    let viewport = egui::ViewportBuilder::default().with_title("aktina").with_app_id("aktina").with_inner_size([1180.0, 800.0]).with_min_inner_size([860.0, 560.0]);
    let options = eframe::NativeOptions { viewport, ..Default::default() };
    // For screenshots and tests: AKTINA_TAB=case opens the second tab.
    let tab = if std::env::var("AKTINA_TAB").is_ok_and(|t| t == "case") { Tab::Case } else { Tab::Run };
    eframe::run_native(
        "aktina",
        options,
        Box::new(move |cc| {
            style(&cc.egui_ctx);
            Ok(Box::new(App { tab, run: run_tab::RunTab::default(), case: case_tab::CaseTab::default() }))
        }),
    )
    .map_err(|e| format!("cannot open a window ({e}). On a server, use: aktina run CONFIG.json"))
}
