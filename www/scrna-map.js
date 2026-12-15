(function () {
  "use strict";
  window.cslBindMap = function (plot, selectedCells, zoomContext, zoom) {
    // Trace order and count change between the annotation and score views.
    // Restore a lasso from its cell IDs whenever Shiny rebuilds the graph.
    if (selectedCells && selectedCells.length) {
      const cells = new Set(Array.isArray(selectedCells) ? selectedCells : [selectedCells]);
      const points = plot.data.map(trace => {
        const matches = [];
        (trace.key || []).forEach((cell, i) => { if (cells.has(cell)) matches.push(i); });
        return matches;
      });
      if (points.some(matches => matches.length)) Plotly.restyle(plot, {selectedpoints: points});
    }
    if (plot.cslFilterLegend) plot.removeListener("plotly_restyle", plot.cslFilterLegend);
    // Legend toggles change Plotly traces locally. Mirror that visibility in
    // the app's filter so the count, selected cells and exports use the same rows.
    plot.cslFilterLegend = function (change) {
      if (!change || !change[0] || !Object.prototype.hasOwnProperty.call(change[0], "visible")) return;
      const mode = document.querySelector("#scrna_embedding_color_mode input:checked");
      const group = document.getElementById("scrna_embedding_filter_values");
      if (!group || !mode || mode.value !== "metadata") return;
      const traces = new Map(plot.data.map(trace => [trace.name, trace.visible !== "legendonly" && trace.visible !== false]));
      let changed;
      group.querySelectorAll("input[type=checkbox]").forEach(box => {
        if (traces.has(box.value) && box.checked !== traces.get(box.value)) {
          box.checked = traces.get(box.value);
          changed = box;
        }
      });
      if (changed) changed.dispatchEvent(new Event("change", {bubbles: true}));
    };
    plot.on("plotly_restyle", plot.cslFilterLegend);
    if (plot.cslIsolateLegend) plot.removeListener("plotly_legenddoubleclick", plot.cslIsolateLegend);
    plot.cslIsolateLegend = function (event) {
      const mode = document.querySelector("#scrna_embedding_color_mode input:checked");
      const group = document.getElementById("scrna_embedding_filter_values");
      if (!group || !mode || mode.value !== "metadata") return;
      const boxes = Array.from(group.querySelectorAll("input[type=checkbox]"));
      const name = plot.data[event.curveNumber]?.name;
      const visible = boxes.filter(box => box.checked).map(box => box.value);
      if (!name || !visible.includes(name)) return;
      let next;
      if (visible.length > 1) {
        group.cslBeforeIsolate = {name, visible};
        next = [name];
      } else if (group.cslBeforeIsolate?.name === name) {
        next = group.cslBeforeIsolate.visible;
        delete group.cslBeforeIsolate;
      } else return;
      boxes.forEach(box => { box.checked = next.includes(box.value); });
      boxes[0].dispatchEvent(new Event("change", {bubbles: true}));
      return false;
    };
    plot.on("plotly_legenddoubleclick", plot.cslIsolateLegend);
    if (plot.cslZoomRange) plot.removeListener("plotly_relayout", plot.cslZoomRange);
    plot.cslZoomRange = function (change) {
      if (!change) return;
      if (change["xaxis.autorange"] || change["yaxis.autorange"]) {
        Shiny.setInputValue("scrna_map_zoom", null);
      } else if (Object.keys(change).some(key => /^[xy]axis\.range(?:\[\d\])?$/.test(key))) {
        const layout = plot._fullLayout;
        const x = layout.xaxis.range, y = layout.yaxis.range;
        const same = (a, b) => b && a.every((n, i) => Math.abs(n - b[i]) <= 1e-8 * Math.max(1, Math.abs(n)));
        const initial = plot.cslInitialRanges;
        const reset = initial && same(x, initial.x) && same(y, initial.y);
        Shiny.setInputValue("scrna_map_zoom", reset ? null : {context: zoomContext, x, y});
      }
    };
    const layout = plot._fullLayout;
    plot.cslInitialRanges = layout ? {x: layout.xaxis.range.slice(), y: layout.yaxis.range.slice()} : null;
    plot.on("plotly_relayout", plot.cslZoomRange);
    if (zoom) Plotly.relayout(plot, {"xaxis.range": zoom.x, "yaxis.range": zoom.y});
  };
})();
