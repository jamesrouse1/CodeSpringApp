// On narrow screens the selector activates the existing Bootstrap tab, so
// Shiny receives the same selection and widget-resize events as a tab click.
(function ($) {
  "use strict";
  var tablists = ".native-results-host .main-tabs > .tabbable > .nav-tabs, " +
                 ".sarek-section-tabs > .tabbable > .nav-tabs";

  function addPicker(list) {
    if (list.previousElementSibling && list.previousElementSibling.classList.contains("explorer-view-picker")) return;
    var links = Array.from(list.querySelectorAll(":scope > li > a[data-toggle='tab']"));
    if (links.length < 2) return;

    var label = document.createElement("label");
    label.className = "explorer-view-picker";
    label.appendChild(document.createTextNode("View"));
    var select = document.createElement("select");
    select.className = "form-control";
    links.forEach(function (link, index) {
      select.add(new Option(link.textContent.trim(), String(index)));
      if (link.parentElement.classList.contains("active")) select.selectedIndex = index;
    });
    label.appendChild(select);
    list.before(label);

    select.addEventListener("change", function () {
      $(links[select.selectedIndex]).tab("show");
    });
    $(list).on("shown.bs.tab", function (event) {
      var index = links.indexOf(event.target);
      if (index >= 0) select.selectedIndex = index;
    });
  }

  $(document).one("shiny:connected", function () {
    Shiny.addCustomMessageHandler("codespring-run-status", function (message) {
      var project = document.getElementById("project_id");
      if (!project || project.value !== message.project) return;

      var steps = new Map(message.steps.map(function (step) { return [step.step, step]; }));
      document.querySelectorAll("#run_step_cards details[data-status-step]").forEach(function (panel) {
        var status = steps.get(panel.dataset.statusStep) ||
          { className: "not-started", label: "Not started", mode: "" };
        var pill = panel.querySelector("summary .status-pill");
        var mode = panel.querySelector("summary .tool-input-mode");
        panel.classList.remove(panel.dataset.statusClass);
        panel.classList.add(status.className);
        panel.dataset.statusClass = status.className;
        pill.className = "status-pill status-log-button " + status.className;
        pill.textContent = status.label;
        mode.textContent = status.mode;
        mode.hidden = !status.mode;
      });
    });
  });

  $(function () {
    var contextToggle = document.getElementById("explorer_context_toggle");
    contextToggle.addEventListener("click", function () {
      var expanded = contextToggle.getAttribute("aria-expanded") === "true";
      contextToggle.setAttribute("aria-expanded", String(!expanded));
    });
    $(document).on("click", "button[data-workspace-tab]", function () {
      var target = this.getAttribute("data-workspace-tab");
      var tab = Array.from(document.querySelectorAll("#web_main_tabs a[data-value]"))
        .find(function (link) { return link.getAttribute("data-value") === target; });
      if (!tab || !tab.getClientRects().length) return;
      $(tab).tab("show");
      tab.focus();
    });
    $(document).on("click", "button[data-csl-log-step]", function (event) {
      if (!window.Shiny) return;
      event.preventDefault();
      event.stopPropagation();
      Shiny.setInputValue("view_submission_logs", {
        step: this.dataset.cslLogStep,
        jobId: this.dataset.cslLogJob || "",
        sample: this.dataset.cslLogSample || "",
        status: this.dataset.cslLogStatus || ""
      }, { priority: "event" });
      var tab = document.querySelector("#web_main_tabs a[data-value='Logs']");
      if (tab && tab.getClientRects().length) tab.focus();
    });
    document.querySelectorAll(tablists).forEach(addPicker);
    // Some standalone viewers have an unnamed tabset. Watch only the root
    // where Shiny replaces the viewer, including when changing projects.
    var host = document.getElementById("native_results_ui");
    if (host) {
      new MutationObserver(function () {
        host.querySelectorAll(tablists).forEach(addPicker);
      }).observe(host, { childList: true });
    }
  });
})(window.jQuery);
