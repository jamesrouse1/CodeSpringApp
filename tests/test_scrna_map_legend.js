const {readFileSync} = require("node:fs");
const {runInNewContext} = require("node:vm");
const assert = require("node:assert/strict");
const {EventEmitter} = require("node:events");

let changes = 0;
const boxes = ["B cells", "T cells", "NK"].map((value, i) => ({
  value, checked: i < 2, dispatchEvent: () => changes++
}));
const mode = {value: "metadata"};
const window = {};
const zooms = [];
const restored = [];
const ranges = [];
const Plotly = {restyle: (plot, change) => restored.push(change.selectedpoints),
  relayout: (plot, change) => ranges.push(change)};
const Shiny = {setInputValue: (name, value) => zooms.push([name, value])};
const group = {querySelectorAll: () => boxes};
const document = {
  querySelector: () => mode,
  getElementById: () => group
};
runInNewContext(readFileSync("www/scrna-map.js", "utf8"), {document, window, Event, Shiny, Plotly});
const plot = new EventEmitter();
plot.data = [{name: "B cells", key: ["b1", "b2"]}, {name: "T cells", key: ["t1"], visible: "legendonly"}];
window.cslBindMap(plot);
window.cslBindMap(plot, ["b2", "t1"]);
assert.deepEqual(Array.from(restored[0], a => Array.from(a)), [[1], [0]]);
window.cslBindMap(plot, "b1");
assert.deepEqual(Array.from(restored[1], a => Array.from(a)), [[0], []]);
assert.equal(plot.listenerCount("plotly_restyle"), 1);
plot.emit("plotly_restyle", [{visible: ["legendonly"]}, [1]]);
assert.deepEqual(boxes.map(box => box.checked), [true, false, false]);
assert.equal(changes, 1);
plot.data[1].visible = true;
mode.value = "score";
plot.emit("plotly_restyle", [{visible: [true]}, [1]]);
assert.equal(changes, 1);
mode.value = "metadata";
plot.emit("plotly_restyle", [{"marker.size": 3}, [1]]);
assert.equal(changes, 1);
plot.emit("plotly_restyle", [{visible: [true]}, [1]]);
assert.deepEqual(boxes.map(box => box.checked), [true, true, false]);
assert.equal(changes, 2);
assert.equal(plot.listenerCount("plotly_legenddoubleclick"), 1);
assert.equal(plot.cslIsolateLegend({curveNumber: 0}), false);
assert.deepEqual(boxes.map(box => box.checked), [true, false, false]);
// Shiny replaces the traces, preserving the group control and its old subset.
plot.data = [plot.data[0]];
window.cslBindMap(plot);
assert.equal(plot.cslIsolateLegend({curveNumber: 0}), false);
assert.deepEqual(boxes.map(box => box.checked), [true, true, false]);
plot._fullLayout = {xaxis: {range: [-3, 4]}, yaxis: {range: [-1, 2]}};
window.cslBindMap(plot, [], "coordinate-file-and-filter", {x: [0, 1], y: [2, 3]});
assert.deepEqual(Array.from(ranges.at(-1)["xaxis.range"]), [0, 1]);
plot._fullLayout = {xaxis: {range: [-3, 3]}, yaxis: {range: [-1, 2]}};
plot.emit("plotly_relayout", {"xaxis.range[0]": -3, "xaxis.range[1]": 4});
assert.equal(zooms.at(-1)[1].context, "coordinate-file-and-filter");
assert.deepEqual(Array.from(zooms.at(-1)[1].x), [-3, 3]);
assert.deepEqual(Array.from(zooms.at(-1)[1].y), [-1, 2]);
plot.emit("plotly_relayout", {"xaxis.autorange": true, "yaxis.autorange": true});
assert.deepEqual(zooms.at(-1), ["scrna_map_zoom", null]);
console.log("UMAP legend visibility updates the matching cell-group selection once.");
