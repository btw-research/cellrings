# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Build the one-file CellRings demonstration from the two verified SVGs.

First run python docs/figures/render.py --check to verify the science against
the bundled coordinates. This stage is standard-library only. It checks the
inputs, extracts both illustrations and embeds the 79 individual path records.
"""

import argparse
import base64
import hashlib
import math
import re
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
PINS = {
    "paths.svg": "8a4b0092ea90511217b85555a90a5a441377219aa2f13588c7a8021f3f76e3cc",
    "windings.svg": "8f6f350a2a60e8e9a0db9c600057ca0ee6193dfdcea85c517e10f909db4a48dd",
    "2490.xyz": "9209b869d5bd71a1e4e45585af465235402e276db6ec10a4e775d21a5c84f814",
}


def verified(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != PINS[path.name]:
        raise ValueError(
            f"Changed input {path}. Review its provenance and geometry first."
        )
    return data


def artwork(name):
    # Inline SVG in HTML needs unprefixed tags.
    data = verified(FIGURES / name).decode()
    return ET.fromstring(data.replace(' xmlns="http://www.w3.org/2000/svg"', ""))


def panels():
    # Crop the two-walk figure into adjacent panels that can reflow on a phone.
    scene = artwork("paths.svg").find("g")
    parts = []
    for key in ("six-bonds", "fifteen-bonds"):
        panel = scene.find(f"g[@id='{key}']")
        if panel is None or panel.find("clipPath") is None:
            raise ValueError(f"Missing projection {key}")
        parts.append(ET.tostring(panel, encoding="unicode"))
    return tuple(parts)


def paths():
    data = artwork("windings.svg")
    groups = {axis: [] for axis in "xyz"}
    seen = set()
    for node in data.findall("./g/g"):
        name, ids = node.find("title").text.split(". ")
        match = re.fullmatch(r"Path ([xyz])(\d+)", name)
        axis, index = match.groups()
        labels = tuple(map(int, ids.split(" → ")))
        if (
            len(labels) != 16
            or len(set(labels)) != 15
            or labels[0] != labels[-1]
            or labels in seen
            or int(index) != len(groups[axis]) + 1
        ):
            raise ValueError(name)
        seen.add(labels)
        points = node.find("polyline").get("points")
        xy = [list(map(float, pair.split(","))) for pair in points.split()]
        if (
            len(xy) != len(labels)
            or xy[-1][1] != xy[0][1]
            or not math.isclose(xy[-1][0] - xy[0][0], 160)
        ):
            raise ValueError(name)
        # Keep the print drawing, including the smaller dots on foreshortened
        # bonds. The individual SVG title needs only the sequence of atom IDs.
        drawing = "".join(
            ET.tostring(item, encoding="unicode")
            for item in node
            if item.tag != "title"
        )
        groups[axis].append((ids, drawing, xy))
    if list(map(len, groups.values())) != [29, 35, 15]:
        raise ValueError("Incomplete gallery")
    return groups


def cell_bits(ids, axis, xyz, side):
    """Three low coordinate bits along one walk, checked against the deposit."""
    path = [xyz[int(i)] for i in ids.split(" → ")]
    address = [0, 0, 0]
    bits = ["0"]
    for a, b in zip(path, path[1:]):
        shift = [round((x - y) / side) for x, y in zip(a, b)]
        target = [y + s * side for y, s in zip(b, shift)]
        if not 0 < math.dist(a, target) < 2.85:
            raise ValueError(f"Broken bond in {ids}")
        address = [x + s for x, s in zip(address, shift)]
        bits.append(str(sum((x % 2) << k for k, x in enumerate(address))))
    if address != [int(k == axis) for k in "xyz"]:
        raise ValueError(f"Wrong terminal shift in {ids}")
    return "".join(bits)


def gallery():
    frame = verified(HERE.parent / "examples/data/2490.xyz").decode().splitlines()
    side = float(re.search(r'Lattice="([0-9.]+)', frame[1])[1])
    xyz = [[float(x) % side for x in row.split()[1:4]] for row in frame[2:]]
    charts, options = [], []
    for axis, records in paths().items():
        charts.append(
            f'<section class="axis" data-axis="{axis}"><h3>{axis} <span>· {len(records)}</span></h3>'
            f'<p id="state-{axis}">Counted</p><div class="paths" aria-hidden="true">'
        )
        options.append(f'<optgroup label="Along {axis}">')
        for index, (ids, drawing, xy) in enumerate(records, 1):
            key = f"{axis}{index}"
            left = xy[0][0] - 5
            top = (min(y for x, y in xy) + max(y for x, y in xy)) / 2 - 22
            charts.append(
                f'<svg id="{key}" viewBox="{left} {top:.2f} 170 44"><title>{ids}</title>'
                f"{drawing}</svg>"
            )
            bits = cell_bits(ids, axis, xyz, side)
            options.append(
                f'<option value="{key}" data-cells="{bits}">{axis}{index} · atom {ids.split()[0]}</option>'
            )
        options.append("</optgroup>")
        charts.append("</div></section>")
    return "\n".join(charts), "\n".join(options)


HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'sha256-__STYLE_HASH__'; script-src 'sha256-__SCRIPT_HASH__'; base-uri 'none'; form-action 'none'">
<title>Two ways back to atom 732 · CellRings</title>
<style>
:root{color-scheme:only light;--ink:#20191b;--accent:#78193e;--rule:#a69b87;--faint:#f5eddb;--muted:#5d554d;color:var(--ink);background:white}
*{box-sizing:border-box}
body{margin:auto;padding:0 clamp(15px,4vw,44px) 32px;max-width:1000px;font:18px/1.52 Georgia,"Times New Roman",serif}
h1,h2,p,figure{margin:0}
header,footer,figcaption,.meta,form,.answer,.gallery,summary,.inspect{font-family:Arial,Helvetica,sans-serif}
header{display:flex;justify-content:space-between;align-items:baseline;border-bottom:1px solid var(--ink);padding:21px 0 11px;font-size:15px}
header strong{font-size:19px;letter-spacing:-.05em}
header span{color:var(--accent);font-weight:700}
h1,h2{font-weight:400;letter-spacing:-.035em;line-height:1.09;text-wrap:balance}
h1{font-size:clamp(36px,6.1vw,60px);margin:35px 0 16px}
h2{font-size:clamp(28px,4vw,38px);margin:0 0 15px}
p+p{margin-top:12px}
a{color:var(--accent);text-underline-offset:3px}
.lead{font-size:clamp(19px,2.7vw,24px);line-height:1.38;max-width:40em}
.pair{display:grid;grid-template-columns:291fr 650fr;gap:1.6%;margin:25px 0 8px}
figure{min-width:0}
figure svg{display:block;width:100%;font-family:Arial,Helvetica,sans-serif;stroke-linejoin:round;stroke-linecap:round}
figcaption{font-size:16px;text-align:center;margin:7px 0}
.meta,footer{font-size:14px;line-height:1.55;color:var(--muted)}
.meta{text-align:center}
.chapter{border-top:1px solid var(--rule);margin-top:30px;padding-top:28px}
form{border-block:1px solid var(--rule);margin-top:21px;padding:13px 0 16px;font-size:16px}
.choice{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:10px}
.buttons{display:flex;flex-wrap:wrap;gap:6px;margin-top:12px}
button,input,select{font:inherit;min-height:44px;border:1px solid var(--muted);background:white;border-radius:2px;color:var(--accent);padding:7px 10px}
button,select,summary{cursor:pointer}
button{font-weight:600;flex:1;white-space:nowrap;touch-action:manipulation}
button[aria-pressed=true]{background:var(--accent);color:white;border-color:var(--accent)}
@media(hover:hover){button[aria-pressed=false]:hover{background:var(--faint)}}
:focus-visible{outline:3px solid var(--accent);outline-offset:3px}
input{width:5em;color:var(--ink)}
label{display:flex;align-items:center;gap:8px}
.answer{font-size:16px;margin:16px 0}
.stats{display:grid;grid-template-columns:1fr 1fr 1fr;background:var(--faint);padding:16px 0;align-items:start;text-align:center;font-size:15px}
.stats div+div{border-left:1px solid var(--rule)}
.stats div{padding:0 6px}
.stats strong{display:block;font:38px/1.15 Georgia,serif;color:var(--accent);font-variant-numeric:tabular-nums}
#reason{margin-top:12px}
#feedback{color:var(--accent);font-weight:bold}
.gallery{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:3%;margin:20px 0 0}
.axis{text-align:center;color:var(--ink);border-top:2px solid currentColor}
.axis h3{margin:8px 0 0;font-size:20px}
.axis p{font-size:14px}
.paths{display:grid;grid-template-columns:1fr 1fr;gap:0 7px;margin-top:8px}
.paths svg{width:100%;display:block;overflow:visible;stroke-linecap:round;stroke-linejoin:round}
.axis.open{color:var(--muted);border-top-style:dashed}
.axis.open .paths{opacity:.19}
@media(prefers-reduced-motion:no-preference){.paths{transition:opacity .28s}}
details{border-top:1px solid var(--rule);margin-top:18px}
summary{color:var(--accent);padding:15px 0;font-size:16px;font-weight:600}
.inspect{font-size:16px;overflow-wrap:anywhere}
.inspect p{margin:12px 0}
#track{display:grid;grid-template-columns:repeat(8,1fr);padding:0;gap:5px;margin:15px 0;list-style:none}
#track li{font-variant-numeric:tabular-nums;text-align:center;background:var(--faint);padding:7px 1px}
#track [data-bit="1"]{background:var(--ink);color:white}
#track sub{font-weight:bold;margin-left:2px}
table{width:100%;text-align:right;font:16px/1.45 Arial,Helvetica,sans-serif;border-collapse:collapse;margin:5px 0 13px;font-variant-numeric:tabular-nums}
caption{text-align:left;font-size:14px;margin-bottom:6px;color:var(--muted)}
th:first-child{text-align:left}
th,td{border-block-end:1px solid var(--rule);padding:6px 1px}
tbody tr:last-child{font-weight:bold;color:var(--accent)}

code{font:14px/1.55 ui-monospace,Consolas,monospace;white-space:pre-wrap;overflow-wrap:anywhere}
pre{margin:12px 0;background:var(--faint);padding:13px;white-space:pre-wrap}
footer{border-top:1px solid var(--ink);margin-top:35px;padding-top:15px}
@media(max-width:660px){
 body{font-size:17px}.pair{grid-template-columns:1fr;gap:10px}
 figure:first-child{width:min(63%,230px);margin:auto}
 figcaption{font-size:15px}.stats{font-size:13px}.stats strong{font-size:31px}
 .choice label{font-size:15px}.buttons{display:grid;grid-template-columns:1fr 1fr}
 .buttons button:last-child{grid-column:1/-1}
 #track{grid-template-columns:repeat(4,1fr)}table{font-size:14px}
 .gallery{display:block}.axis{margin-top:12px}
 .axis h3,.axis p{display:inline-block;margin:7px 4px 0}
 .axis h3{font-size:18px}.paths{grid-template-columns:repeat(4,1fr);gap:2px 6px}
 .meta{font-size:13px}.inspect label{flex-wrap:wrap}
}
@media print{body{font-size:12pt}form,.inspect{display:none}.gallery,.pair{break-inside:avoid}.paths{transition:none}}
</style>
</head>
<body>
<header><strong>btw, research</strong><span>CellRings</span></header>
<main>
<h1>Two ways back to atom 732</h1>
<p class="lead">Both walks start at silicon atom 732, take the bond to 166 and finish with the bond from 216 to 732. Only one closes a ring.</p>
<div class="pair">
<figure>
<svg viewBox="0 38 291 274" role="img" aria-label="Six bonds from 732 cross the bottom of the cell and cross back. The walk closes at the same atom.">
__RING__
</svg>
<figcaption>6 bonds · same atom</figcaption>
</figure>
<figure>
<svg viewBox="310 38 650 274" role="img" aria-label="Fifteen bonds reach an image of 732 one cell to the right, 27.46 angstroms away.">
__WALK__
</svg>
<figcaption>15 bonds · same label, one cell away</figcaption>
</figure>
</div>
<p class="meta">Amorphous silicon, frame 2490. Dashed lines mark cell boundaries. Shading marks the neighbouring cell. The two views use different scales.</p>

<section class="chapter">
<h2>Which part of the address matters?</h2>
<p>A simulation stores 1,000 atoms in a cube. Repeat it in every direction. Now an atom has both a number and the address <i>(x, y, z)</i> of its cube.</p>
<p>Keep only the numbers and a ring counter reports <strong>79 rings of length fifteen</strong>. Every one ends in a neighbouring cube. Of those walks, 29 move one cube along <i>x</i>, 35 along <i>y</i> and 15 along <i>z</i>.</p>
<p>Give each atom two copies, 0 and 1. Doubling along <i>x</i> switches copies on crossings along <i>x</i>. The parity rule switches on every single face crossing, whichever the axis.</p>
<form id="experiment" hidden>
<div class="choice">
<strong>How many false rings will remain per original cell?</strong>
<label for="guess">Your guess (optional) <input id="guess" type="number" inputmode="numeric" min="0" max="79" step="1" autocomplete="off" placeholder="0–79"></label>
</div>
<div class="buttons" role="group" aria-label="Try a rule and check your prediction">
<button value="x" aria-pressed="false">Double x</button>
<button value="y" aria-pressed="false">Double y</button>
<button value="z" aria-pressed="false">Double z</button>
<button value="parity" aria-pressed="false">Parity</button>
<button value="one" aria-pressed="true" formnovalidate>One cell</button>
</div>
</form>
<noscript><p>The plate shows the one-cell result. Enable JavaScript to compare rules, or read the counts below.</p></noscript>
<div class="answer" role="status" aria-live="polite" aria-atomic="true">
<div class="stats">
<div><strong id="per">79</strong>False rings per cell</div>
<div><strong id="raw">79</strong>False rings in graph</div>
<div><strong id="vertices">1,000</strong>Graph vertices</div>
</div>
<p id="reason"><span id="feedback"></span><span id="explanation">One cell keeps no address. Every walk below appears to close.</span></p>
</div>
<p class="meta">Each trace shows one actual path. Dark paths are still counted. Faded paths end in the other copy.</p>
<div class="gallery">
__GALLERY__
</div>

<details class="inspect" id="inspect" hidden>
<summary>Follow a path bond by bond</summary>
<label for="chosen">Path <select id="chosen">
__OPTIONS__
</select></label>
<p>Read left to right. The small number below each atom label is its copy under the selected rule.</p>
<ol id="track"></ol>
<p id="endpoint" aria-live="polite"></p>
</details>

<details>
<summary>Check the counts and the division by two</summary>
<table>
<caption>Apparent fifteen-bond rings in frame 2490</caption>
<thead><tr><th scope="col">Rule</th><th scope="col">Copies</th><th scope="col">In graph</th><th scope="col">Per cell</th></tr></thead>
<tbody>
<tr><th scope="row">One cell</th><td>1</td><td>79</td><td>79</td></tr>
<tr><th scope="row">Double x</th><td>2</td><td>100</td><td>50</td></tr>
<tr><th scope="row">Double y</th><td>2</td><td>88</td><td>44</td></tr>
<tr><th scope="row">Double z</th><td>2</td><td>128</td><td>64</td></tr>
<tr><th scope="row">Parity</th><td>2</td><td>0</td><td>0</td></tr>
</tbody>
</table>
<p>With two copies, each surviving path can start in copy 0 or copy 1. Both versions appear in the graph. Divide by two for the count per original cell. No genuine fifteen-bond rings occur in this sample.</p>
</details>
</section>

<section class="chapter">
<h2>Why one bit is enough here</h2>
<p>Colour the cubes like a three-dimensional chessboard. Give each cube copy 0 when <i>x + y + z</i> is even and copy 1 when it is odd. The six-bond walk changes colour twice. The longer one changes once.</p>
<p>A shortest-path ring has no shortcut between any two of its atoms. In this graph the first walk to a different image of its starting atom takes fifteen bonds. A shortcut across a shorter arc of any ring through fifteen would take at most six bonds. Going out by that shortcut and back by the arc takes at most thirteen, too few to reach a different image.</p>
<p>So the bit separates every false return in this range and preserves the shortest-path test. With parity the finite graph has <strong>2,000 vertices</strong>. Divide its counts by two to compare with the periodic calculation.</p>
<details>
<summary>What happens at 21 bonds?</summary>
<p>For this frame the bit works through twenty. At twenty-one, one walk from atom 9 reaches its image at <i>(1, −1, 0)</i>. Both ends have even parity. The minimum rises to four copies. The script checks displacements and one false ring in the parity graph. The histogram API stops at twenty.</p>
</details>
<details>
<summary>Run the experiment</summary>
<p>From the CellRings repository root, use a fresh Python 3.10+ environment with Python headers, CMake 3.18+ and a C++17 compiler.</p>
<pre><code>python -m pip install .
python examples/frame2490.py</code></pre>
<p>The script builds the graph from the deposited coordinates with bonds strictly shorter than 2.85 Å. It checks both walks and compares the counts with a direct periodic search. To verify all the plotted paths, run <code>python docs/figures/render.py --check</code> with NumPy installed.</p>
<p class="meta">Frame SHA-256 <code>__SHA__</code></p>
</details>
</section>
</main>
<footer>
<p>Nick Oak · CellRings · btw, research. OpenAI Codex assisted with engineering, experiments, verification and writing.</p>
<p>Original text and figures by Nick Oak are available under <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. The viewer code is available under the <a href="https://polyformproject.org/licenses/noncommercial/1.0.0">PolyForm Noncommercial License 1.0.0</a>.</p>
<p>Coordinates from <a href="https://doi.org/10.5281/zenodo.14203730">Louise A. M. Rosset, David A. Drabold and Volker L. Deringer (2025)</a>, <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. We selected frame 2490, recomputed the bonds and projected the paths. <a href="https://doi.org/10.1038/s41467-025-57406-4">Read the silicon study</a>.</p>
<p>This file works offline. The controls apply the selected rule to 79 recorded paths. Only the reference links open the web.</p>
</footer>
<script>
"use strict";
const byId = id => document.getElementById(id);
const form = byId("experiment");
const routes = Array.from(document.querySelectorAll(".axis"));
const masks = {one:0, x:1, y:2, z:4, parity:7};
let rule = "one";

// Each of the three low bits encodes one coordinate modulo two.
function copy(cell, mode) {
  const bits = cell & masks[mode];
  return (bits ^ (bits >> 1) ^ (bits >> 2)) & 1;
}
function inspectPath() {
  const chosen = byId("chosen").selectedOptions[0];
  const labels = byId(chosen.value).querySelector("title").textContent.split(" → ");
  const bits = Array.from(chosen.dataset.cells, cell => copy(Number(cell),rule));
  const items = labels.map((label, i) => {
    const li = document.createElement("li");
    const number = document.createElement("sub");
    number.textContent = bits[i];
    li.append(label, number);
    li.dataset.bit = bits[i];
    li.setAttribute("aria-label", "Atom " + label + ", copy " + bits[i]);
    return li;
  });
  byId("track").replaceChildren(...items);
  const end = bits[bits.length-1];
  byId("endpoint").textContent = "The walk reaches the next image of atom " + labels[0] +
    " along " + chosen.value[0] + ". The counter sees " +
    (end ? "different copies and leaves the path open." : "the same copy and counts a false ring.");
}
function apply(mode, forecast) {
  rule = mode;
  let count = 0;
  const terms = [];
  const copies = rule === "one" ? 1 : 2;
  for (const button of form.querySelectorAll("button")) {
    button.setAttribute("aria-pressed", String(button.value === rule));
  }
  for (const route of routes) {
    const axis = route.dataset.axis;
    const open = copy(masks[axis], rule) === 1;
    const n = route.querySelectorAll("svg").length;
    route.classList.toggle("open", open);
    byId("state-" + axis).textContent = open ? "Separated" : "Counted";
    if (!open) { count += n; terms.push(n); }
  }
  byId("per").textContent = count;
  byId("raw").textContent = copies * count;
  byId("vertices").textContent = copies === 1 ? "1,000" : "2,000";
  byId("feedback").textContent = forecast === "" ? "" :
    (Number(forecast) === count ? "Exactly. " : "Your prediction was " + forecast + ". ");
  let sentence;
  if (rule === "one") {
    sentence = "One cell keeps no address. Every walk below appears to close.";
  } else if (rule === "parity") {
    sentence = "Every walk changes the parity of x + y + z. All 79 paths end in the other copy.";
  } else {
    sentence = "Doubling along " + rule + " separates " + (79 - count) +
      " paths. The other " + terms.join(" + ") + " = " + count +
      " still close in the graph, once for each starting copy.";
  }
  byId("explanation").textContent = sentence;
  inspectPath();
}
form.addEventListener("submit", event => {
  event.preventDefault();
  const mode = event.submitter ? event.submitter.value : "x";
  const guess = byId("guess");
  apply(mode, mode === "one" ? "" : guess.value);
  guess.value = "";
});
byId("chosen").addEventListener("change", inspectPath);
apply("one", "");
form.hidden = false;
byId("inspect").hidden = false;
</script>
</body>
</html>
"""


def inline_hash(tag):
    # Pin only the trusted template, before inserting the SVGs and path data.
    # The newlines next to the tags are part of the browser's hash input.
    (body,) = re.findall(f"<{tag}>(.*?)</{tag}>", HTML, re.DOTALL)
    return base64.b64encode(hashlib.sha256(body.encode()).digest()).decode("ascii")


def build():
    ring, walk = panels()
    charts, options = gallery()
    return (
        HTML.replace("__STYLE_HASH__", inline_hash("style"))
        .replace("__SCRIPT_HASH__", inline_hash("script"))
        .replace("__RING__", ring)
        .replace("__WALK__", walk)
        .replace("__GALLERY__", charts)
        .replace("__OPTIONS__", options)
        .replace("__SHA__", PINS["2490.xyz"])
        .encode()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Check the shipped page without writing it"
    )
    output = HERE / "atom732.html"
    rendered = build()
    if parser.parse_args().check:
        if output.read_bytes() != rendered:
            raise SystemExit("Stale atom732.html")
    else:
        output.write_bytes(rendered)
    print(
        f"Verified {output.name} ({len(rendered):,} bytes) against the frame and both figures."
    )
