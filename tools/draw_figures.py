#!/usr/bin/env python3
"""Draws the figures of the README and the paper into docs/images. The numbers come from
`cargo run --release -p aktina --example illustration`; change them here when the model changes."""
import math
import pathlib
import random

FONT = "Inter, 'Segoe UI', 'Helvetica Neue', Arial, sans-serif"
SUN, HEAT, INK = "#FFC23D", "#FF6A4D", "#12233F"
F = dict(sun=334, back=104, air=79, ground=184, bounce=33, space=236, down=317, up=383)
T = [(64.8, 254), (50.1, 267), (44.8, 261), (38.9, 244), (33.3, 229), (28.7, 222), (25.1, 219), (22.2, 217), (19.5, 215), (17.4, 214), (15.2, 214),
     (13.3, 217), (11.8, 220), (10.3, 225), (9.1, 232), (8.1, 238), (7.1, 244), (6.1, 251), (5.2, 257), (4.3, 263), (3.6, 268), (3.0, 272), (2.6, 274),
     (2.1, 276), (1.7, 278), (1.3, 280), (1.0, 282), (0.7, 283), (0.5, 284), (0.2, 285), (0.0, 286)]
OUT = pathlib.Path(__file__).resolve().parent.parent / "docs/images"


def text(x, y, s, size=20, fill="#fff", weight=400, anchor="start", extra=""):
    return f'<text x="{x:g}" y="{y:g}" font-size="{size}" fill="{fill}" font-weight="{weight}" text-anchor="{anchor}" {extra}>{s}</text>'


def cloud(x, y, w, h, seed, dark="#C9D6E6", light="#FFFFFF"):
    """A puffy cloud with a flat base: circles, shaded from the top."""
    r = random.Random(seed)
    circles = []
    for i in range(15):
        u = (i + 0.5) / 15
        top = math.sin(math.pi * u) ** 0.7
        size = h * (0.28 + 0.27 * top) * r.uniform(0.85, 1.12)
        circles.append((x + w * (0.08 + 0.84 * u), y + h - size - top * h * 0.42 * r.uniform(0.6, 1.1), size))
    k = f"c{seed}"
    out = f'<clipPath id="{k}"><rect x="{x - 40}" y="{y - h}" width="{w + 80}" height="{2 * h - 2}"/></clipPath><g clip-path="url(#{k})">'
    out += "".join(f'<circle cx="{a:.1f}" cy="{b + 5:.1f}" r="{c:.1f}" fill="{dark}"/>' for a, b, c in circles)
    out += "".join(f'<circle cx="{a:.1f}" cy="{b - 2:.1f}" r="{c * 0.93:.1f}" fill="{light}"/>' for a, b, c in circles)
    return out + "</g>"


def cirrus(x, y, w, seed):
    r = random.Random(seed)
    out = ""
    for i in range(11):
        a, b = x + r.uniform(0, 0.45) * w, y + r.uniform(-15, 15)
        length = r.uniform(0.35, 0.55) * w
        out += (f'<path d="M{a:.0f} {b:.0f} q{length * 0.45:.0f} {-r.uniform(7, 18):.0f} {length:.0f} {-r.uniform(1, 9):.0f}" fill="none" stroke="#fff" '
                f'stroke-width="{r.uniform(2.5, 7):.1f}" stroke-linecap="round" opacity="{r.uniform(0.35, 0.8):.2f}"/>')
    return out


def head(x, y, w, up, color):
    """An arrow head with its tip at y."""
    s = 1 if up else -1
    a, h = w / 2 + 11, 24 + 0.28 * w
    return f'<path d="M{x} {y} l{a} {s * h} h{-2 * a} z" fill="{color}"/>', y + s * h


def tag(x, y, value, line1, line2="", color="#fff", anchor="start"):
    out = text(x, y, value, 34, color, 700, anchor) + text(x, y + 25, line1, 18, "#fff", 500, anchor)
    return out + (text(x, y + 47, line2, 18, "#fff", 500, anchor) if line2 else "")


def atmosphere():
    W, H, ground, top = 1280, 900, 760, 150
    k = 0.155                                        # pixels of arrow width per W m-2
    marks = [(0, ground), (2, 600), (5, 465), (10, 335), (20, 232), (50, 176), (65, top)]        # more room near the ground

    def y(z):
        for (a, p), (b, q) in zip(marks, marks[1:]):
            if z <= b:
                return p + (q - p) * (z - a) / (b - a)
        return top

    r = random.Random(4)
    s = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="{FONT}" role="img" aria-label="Solar and thermal radiation in one column of air, computed by aktina">
<defs>
<linearGradient id="sky" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#070D22"/><stop offset=".16" stop-color="#0E1F4A"/><stop offset=".42" stop-color="#1F4F8F"/><stop offset=".75" stop-color="#4287BE"/><stop offset=".88" stop-color="#7FB1CF"/></linearGradient>
<radialGradient id="sun"><stop offset="0" stop-color="#FFF6D8"/><stop offset=".33" stop-color="#FFD76A"/><stop offset=".4" stop-color="#FFC23D" stop-opacity=".5"/><stop offset="1" stop-color="#FFC23D" stop-opacity="0"/></radialGradient>
<linearGradient id="dust" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#D9A766" stop-opacity="0"/><stop offset="1" stop-color="#D9A766" stop-opacity=".62"/></linearGradient>
<linearGradient id="solar" x1="0" y1="{top - 60}" x2="0" y2="{ground}" gradientUnits="userSpaceOnUse"><stop offset="0" stop-color="#FFE08A"/><stop offset="1" stop-color="#FFB81F"/></linearGradient>
<linearGradient id="back" x1="0" y1="{top - 60}" x2="0" y2="560" gradientUnits="userSpaceOnUse"><stop offset="0" stop-color="#FFD769"/><stop offset="1" stop-color="#FFC23D" stop-opacity=".85"/></linearGradient>
<linearGradient id="down" x1="0" y1="250" x2="0" y2="{ground}" gradientUnits="userSpaceOnUse"><stop offset="0" stop-color="#FF6A4D" stop-opacity="0"/><stop offset=".55" stop-color="#FF6A4D" stop-opacity=".8"/><stop offset="1" stop-color="#FF5A3C"/></linearGradient>
<linearGradient id="fade" x1="0" x2="1"><stop offset="0" stop-color="#FFC23D" stop-opacity="0"/><stop offset="1" stop-color="#FFC23D" stop-opacity=".95"/></linearGradient>
<linearGradient id="sea" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#2C7DA6"/><stop offset="1" stop-color="#0F4468"/></linearGradient>
<linearGradient id="land" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#7DA35B"/><stop offset="1" stop-color="#3C6638"/></linearGradient>
</defs>
<rect width="{W}" height="{H}" fill="url(#sky)"/>'''
    s += "".join(f'<circle cx="{r.uniform(0, W):.0f}" cy="{r.uniform(4, 120):.0f}" r="{r.uniform(.6, 1.7):.1f}" fill="#fff" opacity="{r.uniform(.3, .9):.2f}"/>' for _ in range(85))
    s += '<circle cx="372" cy="10" r="150" fill="url(#sun)"/>'
    # the layers of the model
    z = [t[0] for t in T]
    s += "".join(f'<line x1="196" x2="{W}" y1="{y((a + b) / 2):.1f}" y2="{y((a + b) / 2):.1f}" stroke="#fff" opacity=".13"/>' for a, b in zip(z, z[1:]))
    s += f'<line x1="196" x2="{W}" y1="{top}" y2="{top}" stroke="#fff" stroke-dasharray="3 7" stroke-width="2" opacity=".75"/>'
    s += text(W - 18, top - 12, "top of the atmosphere", 17, "#DCE8FA", 500, "end")
    # dust
    s += f'<rect x="196" y="{y(5):.0f}" width="{W - 196}" height="{ground - y(5) + 8:.0f}" fill="url(#dust)"/>'
    s += "".join(f'<circle cx="{r.uniform(200, W):.0f}" cy="{ground - abs(r.gauss(0, 60)):.0f}" r="{r.uniform(1, 2.7):.1f}" fill="#8A5A20" opacity="{r.uniform(.35, .75):.2f}"/>' for _ in range(260))
    # ground: sea, hills
    s += f'<rect y="{ground}" width="{W}" height="{H - ground}" fill="url(#sea)"/>'
    s += "".join(f'<path d="M{a:.0f} {b:.0f} q14 -5 28 0 t28 0" fill="none" stroke="#BFE3F2" opacity=".45" stroke-width="2"/>' for a, b in ((900 + 47 * (i % 8) + 21 * (i % 3), ground + 22 + 17 * (i // 5)) for i in range(20)))
    s += f'<path d="M0 {ground + 6} C120 {ground - 22} 210 {ground - 26} 330 {ground - 4} S560 {ground - 14} 700 {ground - 2} S850 {ground + 14} 905 {ground + 40} C880 {ground + 80} 800 {ground + 100} 780 {H} H0 z" fill="url(#land)"/>'
    for i in range(24):
        a, b, c = r.uniform(12, 740), 0, r.uniform(8, 15)
        b = ground + r.uniform(34, 70)
        s += f'<path d="M{a:.0f} {b:.0f} l{c * .55:.0f} {c * 1.7:.0f} h{-c * 1.1:.0f} z" fill="#27502C" opacity=".85"/>'

    # solar beam: loses light on its way down
    x, w0, w1 = 372, k * F["sun"], k * F["ground"]
    tip, neck = head(x, ground - 2, w1, False, "#FFB81F")
    a, b = y(9.2), y(1.7)
    s += f'<path d="M{x - w0 / 2} {top - 62} H{x + w0 / 2} V{a} C{x + w0 / 2} {a + 60} {x + w1 / 2} {b - 80} {x + w1 / 2} {b} V{neck + 1} H{x - w1 / 2} V{b} C{x - w1 / 2} {b - 80} {x - w0 / 2} {a + 60} {x - w0 / 2} {a} z" fill="url(#solar)" opacity=".95"/>' + tip
    # absorbed in the air
    m, h = y(5.6), k * F["air"]
    s += f'<rect x="222" y="{m - h / 2:.1f}" width="{x - w0 / 2 - 218:.1f}" height="{h:.1f}" fill="url(#fade)"/>'
    # back to space
    x2, w = 600, k * F["back"]
    tip, neck = head(x2, top - 66, w, True, "#FFD769")
    m2 = y(3.2)
    s += f'<path d="M{x + 10} {m2 - 46} C{x + 90} {m2 + 38} {x2} {m2 + 34} {x2} {m2 - 80} V{neck - 1}" fill="none" stroke="url(#back)" stroke-width="{w:.1f}"/>' + tip
    # reflected by the ground
    x3, w = 468, k * F["bounce"]
    tip, neck = head(x3, ground - 62, w, True, SUN)
    s += f'<path d="M{x + 4} {ground - 6} Q{x3} {ground + 4} {x3} {neck - 1}" fill="none" stroke="{SUN}" stroke-width="{w:.1f}"/>' + tip
    # clouds in front of the beam
    s += cirrus(430, y(9.9), 350, 3) + cloud(640, y(4.75), 168, 56, 8, "#B9C9DC") + cloud(462, y(2.0) - 8, 236, 82, 5)

    # thermal
    xu, wa, wb = 905, k * F["up"], k * F["space"]
    tip, neck = head(xu, top - 66, wb, True, "#FF8A6E")
    s += f'<path d="M{xu - wa / 2} {ground + 2} V{y(1.2)} C{xu - wa / 2} {y(5)} {xu - wb / 2} {y(6)} {xu - wb / 2} {y(10)} V{neck - 1} H{xu + wb / 2} V{y(10)} C{xu + wb / 2} {y(6)} {xu + wa / 2} {y(5)} {xu + wa / 2} {y(1.2)} V{ground + 2} z" fill="{HEAT}" opacity=".93"/>' + tip
    xd, w = 1100, k * F["down"]
    tip, neck = head(xd, ground - 2, w, False, "#FF5A3C")
    s += f'<path d="M{xd} {y(11.5)} C{xd + 3} {y(7)} {xd + w / 2} {y(5)} {xd + w / 2} {y(1.8)} V{neck + 1} H{xd - w / 2} V{y(1.8)} C{xd - w / 2} {y(5)} {xd - 3} {y(7)} {xd} {y(11.5)} z" fill="url(#down)"/>' + tip
    # heat waves given off by cloud and gas
    for a, b in ((1012, 7.6), (1168, 5.9), (1000, 5.0), (1176, 4.4)):
        s += f'<path d="M{a} {y(b):.0f} q9 -9 18 0 t18 0 t18 0" fill="none" stroke="#FFB7A5" stroke-width="3" stroke-linecap="round" opacity=".9"/>'

    # labels
    s += text(432, 44, "SOLAR", 22, SUN, 700, extra='letter-spacing="2"') + text(1000, 44, "THERMAL", 22, "#FF9C84", 700, extra='letter-spacing="2"')
    s += tag(414, 100, str(F["sun"]), "from the sun", color="#FFE08A")
    s += tag(626, 100, str(F["back"]), "back to space", color="#FFE08A")
    s += tag(942, 100, str(F["space"]), "to space", color="#FFB7A5")
    s += tag(214, m - 34, str(F["air"]), "", color="#FFE08A") + text(214, m + 34, "absorbed", 18, "#fff", 500) + text(214, m + 56, "by the air", 18, "#fff", 500)
    s += text(330, ground - 66, str(F["ground"]), 34, "#fff", 700, "end") + text(330, ground - 41, "to the ground", 18, "#fff", 500, "end")
    s += text(488, ground - 26, str(F["bounce"]), 26, "#fff", 700) + text(526, ground - 27, "reflected by the ground", 18, "#fff", 500)
    s += text(xu - wa / 2 - 12, ground - 96, str(F["up"]), 34, "#fff", 700, "end") + text(xu - wa / 2 - 12, ground - 71, "from the ground", 18, "#fff", 500, "end")
    s += text(xd + w / 2 + 14, ground - 78, str(F["down"]), 34, "#fff", 700) + text(xd + w / 2 + 14, ground - 53, "back to the", 18, "#fff", 500) + text(xd + w / 2 + 14, ground - 31, "ground", 18, "#fff", 500)
    s += text(700, y(9.9) - 24, "ice cloud", 17, "#fff", 500) + text(724, y(4.75) + 78, "middle cloud", 17, "#fff", 500, "middle") + text(580, y(2.0) + 46, "low water cloud", 18, "#38506E", 600, "middle")
    s += text(1128, y(8.6), "gases and clouds", 17, "#FFD9CF", 500) + text(1128, y(8.6) + 22, "give off heat", 17, "#FFD9CF", 500)
    s += text(W - 18, y(2.3), "dust and", 17, "#FFF1DC", 500, "end") + text(W - 18, y(2.3) + 21, "other aerosol", 17, "#FFF1DC", 500, "end")
    # panel: temperature
    s += f'<rect width="196" height="{H}" fill="#0A1430" opacity=".72"/>'
    s += text(18, 44, "Temperature", 20, "#fff", 700) + text(18, 68, "of the air layers", 17, "#DCE8FA")
    tx = lambda t: 62 + (t - 210) * 1.45
    for km in (0, 2, 5, 10, 20, 50):
        s += text(46, y(km) + 6, str(km), 17, "#DCE8FA", 500, "end") + f'<line x1="54" x2="186" y1="{y(km):.1f}" y2="{y(km):.1f}" stroke="#fff" opacity=".2"/>'
    s += text(18, 112, "height, km", 17, "#DCE8FA")
    pts = " ".join(f"{tx(t):.1f},{y(h):.1f}" for h, t in T)
    s += f'<polyline points="{pts}" fill="none" stroke="#8FD3FF" stroke-width="4" stroke-linejoin="round" stroke-linecap="round"/>'
    s += "".join(f'<circle cx="{tx(t):.1f}" cy="{y(h):.1f}" r="4" fill="#fff"/>' for h, t in T[::2])
    s += text(tx(214) + 14, y(17) + 4, "−59 °C", 17, "#fff", 600) + text(184, ground + 27, "13 °C", 17, "#fff", 600, "end")
    s += f'<rect y="{H - 46}" width="{W}" height="46" fill="#0A1430" opacity=".82"/>'
    s += text(W / 2, H - 17, "Watts per square metre, mean of one day in March at 40.6° N, computed by aktina. Arrow widths are to scale.", 18, "#fff", 500, "middle")
    (OUT / "atmosphere.svg").write_text(s + "</svg>\n")


def how_it_works():
    W, H = 1280, 560
    s = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="{FONT}" role="img" aria-label="The four steps of aktina">
<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#0A1430"/><stop offset="1" stop-color="#1B3F78"/></linearGradient>
<linearGradient id="seen" x1="0" x2="1"><stop offset="0" stop-color="#8A5CFF"/><stop offset=".25" stop-color="#3D7BFF"/><stop offset=".5" stop-color="#35C48D"/><stop offset=".72" stop-color="#FFD24A"/><stop offset="1" stop-color="#FF4F3A"/></linearGradient></defs>
<rect width="{W}" height="{H}" fill="url(#bg)"/>'''
    cards = [("1", "The column", ["Satellite and reanalysis files", "give air, gases, aerosol,", "clouds and ground."]),
             ("2", "The colours", ["32 solar and 32 thermal", "spectral points hold the", "absorption of every gas."]),
             ("3", "The layers", ["Each layer reflects, transmits", "and emits, along four solar", "and four thermal directions."]),
             ("4", "The mean", ["Every mix of clouds and a few", "sun angles are solved, then", "added by their share."])]
    for i, (n, title, lines) in enumerate(cards):
        x = 28 + 309 * i
        s += f'<rect x="{x}" y="28" width="297" height="{H - 56}" rx="16" fill="#fff" opacity=".07"/>'
        s += f'<circle cx="{x + 38}" cy="68" r="19" fill="{SUN}"/>' + text(x + 38, 75, n, 21, INK, 700, "middle") + text(x + 68, 76, title, 24, "#fff", 700)
        s += "".join(text(x + 20, 434 + 27 * k, t, 18.5, "#E4EDFB") for k, t in enumerate(lines))
    # 1: a column of layers
    x, r = 28 + 88, random.Random(2)
    for k in range(11):
        c = ("#10265A", "#153168", "#1B3E7C", "#224C90", "#2B5BA2", "#366BB2", "#457CC0", "#588ECB", "#7BA5CB", "#A5AFAF", "#C9A56E")[k]
        s += f'<rect x="{x}" y="{122 + 21 * k}" width="122" height="20" fill="{c}"/>'
    s += f'<rect x="{x}" y="353" width="122" height="22" rx="3" fill="#5C8A48"/>' + cirrus(x + 14, 178, 100, 4) + cloud(x + 26, 274, 78, 30, 9)
    s += "".join(f'<circle cx="{x + r.uniform(4, 118):.0f}" cy="{r.uniform(318, 350):.0f}" r="2" fill="#7A4E18"/>' for _ in range(22))
    # 2: the spectrum
    x = 28 + 309 + 24
    s += text(x, 142, "solar", 18, SUN, 600) + text(x, 272, "thermal", 18, "#FF9C84", 600)
    bars = ["#6A35C9"] * 4 + ["#3D7BFF", "#35B07A", "#F04A36"] + [f"hsl(8,{66 - k}%,{41 - k}%)" for k in range(25)]      # 4 UV, 3 visible, 25 near-infrared
    s += "".join(f'<rect x="{x + 7.8 * k:.1f}" y="156" width="6.8" height="70" fill="{c}"/>' for k, c in enumerate(bars))
    s += "".join(f'<rect x="{x + 7.8 * k:.1f}" y="286" width="6.8" height="70" fill="hsl({12 - .3 * k:.0f},{85 - k}%,{64 - k}%)"/>' for k in range(32))
    s += text(x, 246, "UV", 15, "#C9D6EE") + text(x + 34, 246, "visible", 15, "#C9D6EE") + text(x + 249, 246, "near-infrared", 15, "#C9D6EE", 400, "end")
    # 3: one layer with four directions
    x = 28 + 618
    for k in range(3):
        s += f'<rect x="{x + 26}" y="{150 + 75 * k}" width="246" height="62" rx="5" fill="#5E93D1" opacity="{.35 + .16 * k}"/>'

    def arrow(x1, y1, x2, y2, color, w=4):
        a = math.atan2(y2 - y1, x2 - x1)
        p = [(x2 - 15 * math.cos(a + d), y2 - 15 * math.sin(a + d)) for d in (.45, -.45)]
        return (f'<line x1="{x1:.0f}" y1="{y1:.0f}" x2="{x2 - 9 * math.cos(a):.0f}" y2="{y2 - 9 * math.sin(a):.0f}" stroke="{color}" stroke-width="{w}"/>'
                f'<path d="M{x2:.0f} {y2:.0f} L{p[0][0]:.0f} {p[0][1]:.0f} L{p[1][0]:.0f} {p[1][1]:.0f} z" fill="{color}"/>')
    cx, cy = x + 98, 256
    s += arrow(cx - 47, 122, cx - 5, cy - 9, "#FFF0BF", 6)
    for deg in (12.2, 52.1):                                    # the angles above the horizon of the two solar directions
        a = math.radians(deg)
        s += "".join(arrow(cx + 10 * e * math.cos(a), cy + 10 * f * math.sin(a), cx + 70 * e * math.cos(a), cy + 70 * f * math.sin(a), SUN) for e, f in ((1, -1), (1, 1)))
    s += f'<circle cx="{cx}" cy="{cy}" r="8" fill="#fff"/>'
    cx = x + 208
    for deg in (14.5, 52.3):                                    # and of the two thermal directions
        a = math.radians(deg)
        s += "".join(arrow(cx + 10 * math.cos(a), cy + 10 * f * math.sin(a), cx + 64 * math.cos(a), cy + 64 * f * math.sin(a), HEAT) for f in (-1, 1))
    s += f'<circle cx="{cx}" cy="{cy}" r="8" fill="{HEAT}"/>'
    # 4: scenes and sun path
    x = 28 + 927
    s += f'<path d="M{x + 30} 226 A119 100 0 0 1 {x + 268} 226" fill="none" stroke="#fff" stroke-dasharray="4 7" stroke-width="2.5" opacity=".75"/><line x1="{x + 18}" x2="{x + 280}" y1="226" y2="226" stroke="#fff" opacity=".6"/>'
    for a, z in ((22, 8), (45, 10), (72, 12), (108, 12), (135, 10)):
        q = math.radians(a + 11)
        s += f'<circle cx="{x + 149 - 119 * math.cos(q):.0f}" cy="{226 - 100 * math.sin(q):.0f}" r="{z}" fill="{SUN}"/>'
    share = (("clear", .38), ("low", .24), ("high", .22), ("both", .16))
    a = x + 20
    for k, (name, f) in enumerate(share):
        w = 258 * f
        s += f'<rect x="{a:.1f}" y="262" width="{w - 4:.1f}" height="94" rx="5" fill="#3E74B5"/>'
        if name in ("high", "both"):
            s += "".join(f'<path d="M{a + 6:.0f} {281 + 6 * j} q{w * .3:.0f} -6 {w - 17:.0f} -2" stroke="#fff" stroke-width="3" fill="none" stroke-linecap="round" opacity=".85"/>' for j in range(2))
        if name in ("low", "both"):
            s += cloud(a + 3, 308, w - 10, 24, 20 + k)
        s += text(a + w / 2 - 2, 377, name, 16, "#E4EDFB", 500, "middle")
        a += w
    (OUT / "how-it-works.svg").write_text(s + "</svg>\n")


def low_sun():
    """Error of solar radiation at the ground with a low sun, two against four streams (docs/VALIDATION.md, section 2)."""
    rows = [("Clear air", .4, .1), ("Aerosol 0.2", 4.8, 1.0), ("Aerosol 0.8", 9.1, 0.0), ("Water cloud 1", 10.4, 0.0), ("Water cloud 4", 11.3, 1.1), ("Water cloud 10", 11.6, .2),
            ("Water cloud 30", 10.1, .3), ("Ice cloud 0.5", 8.2, .1), ("Ice cloud 2", 9.5, 1.5), ("Ice cloud 8", 9.6, .2)]
    W, H, x0, k = 1000, 620, 210, 58
    ink, soft = "#1F2A3A", "#5A6675"
    s = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="{FONT}" role="img" aria-label="Error with two and four streams"><rect width="{W}" height="{H}" fill="#fff"/>'
    s += text(24, 40, "Four directions of light remove most of the low-sun error", 25, ink, 700)
    s += text(24, 68, "Solar radiation at the ground, size of the error against 16 streams, sun 12° above the horizon. Labels: optical depth", 17, soft)
    s += '<rect x="24" y="86" width="16" height="16" rx="3" fill="#A9B2BD"/>' + text(48, 100, "two streams", 17, ink) + '<rect x="160" y="86" width="16" height="16" rx="3" fill="#2A78D6"/>' + text(184, 100, "four streams", 17, ink)
    for g in range(0, 13, 2):
        s += f'<line x1="{x0 + g * k}" x2="{x0 + g * k}" y1="122" y2="{H - 42}" stroke="#E3E7EC"/>' + text(x0 + g * k, H - 18, f"{g} %", 16, soft, 400, "middle")
    for i, (name, two, four) in enumerate(rows):
        y = 130 + 45 * i
        s += text(x0 - 12, y + 21, name, 17, ink, 500, "end")
        for v, dy, c in ((two, 0, "#A9B2BD"), (four, 17, "#2A78D6")):
            w = max(v * k, 2)
            s += f'<path d="M{x0} {y + dy} h{w - min(4, w):.1f} q{min(4, w)} 0 {min(4, w)} 4 v7 q0 4 {-min(4, w)} 4 h{-(w - min(4, w)):.1f} z" fill="{c}"/>'
        s += text(x0 + two * k + 8, y + 13, f"{two:.1f}", 15, soft) + text(x0 + max(four * k, 2) + 8, y + 30, f"{four:.1f}", 15, soft)
    (OUT / "low-sun.svg").write_text(s + "</svg>\n")


if __name__ == "__main__":
    atmosphere()
    how_it_works()
    low_sun()
