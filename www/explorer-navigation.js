// On narrow screens the selector activates the existing Bootstrap tab, so
// Shiny receives the same selection and widget-resize events as a tab click.
(function ($) {
  "use strict";
  var tablists = ".native-results-host .main-tabs > .tabbable > .nav-tabs, " +
                 ".sarek-section-tabs > .tabbable > .nav-tabs";

  // A srcdoc report inherits the app's base URL. Keep its table of contents
  // inside the report while allowing the report's own interactive controls.
  document.addEventListener("load", function (event) {
    var frame = event.target;
    if (!(frame instanceof HTMLIFrameElement) || !frame.classList.contains("csl-html-report")) return;
    var report = frame.contentDocument;
    if (!report || report.location.pathname !== "srcdoc") return;
    report.addEventListener("click", function (event) {
      if (event.defaultPrevented || event.button !== 0 || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
      var link = event.target.closest("a[href^='#']");
      if (!link || link.target || link.hasAttribute("data-toggle") || link.hasAttribute("data-bs-toggle")) return;
      var fragment = link.getAttribute("href").slice(1);
      if (!fragment) return;
      var id;
      try { id = decodeURIComponent(fragment); } catch (error) { return; }
      var section = report.getElementById(id) || report.getElementsByName(id)[0];
      if (section) {
        event.preventDefault();
        section.scrollIntoView();
      }
    });
  }, true);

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

  // Inspection can finish before Shiny has mounted the newly available steps.
  var pendingAdvances = new Map();
  var advanceFrame = null;

  function activeProject() {
    var project = document.getElementById("project_id");
    return project ? project.value : "";
  }

  function setPanelOpen(panel, open, project, previousId) {
    var id = panel ? panel.id : previousId;
    if (!id) return;
    // The existing accordion restore logic uses this same key on a re-render.
    try {
      window.sessionStorage.setItem("codespring-tool-panel:" + project + ":" + id, open ? "open" : "closed");
    } catch (error) { /* The current accordion still works without browser storage. */ }
    if (panel) panel.open = open;
  }

  function submittedPanel(panels, step, id) {
    var matches = panels.filter(function (panel) { return panel.dataset.statusStep === step; });
    if (id) return matches.find(function (panel) { return panel.id === id; });
    return matches.find(function (panel) { return panel.open; }) || matches[0];
  }

  function advancePanels() {
    if (!pendingAdvances.size) return;
    var host = document.getElementById("run_step_cards");
    if (!host || !host.getClientRects().length) return;
    var panels = Array.from(host.querySelectorAll("details.tool-panel[data-status-step]"))
      .filter(function (panel) { return panel.getClientRects().length; });
    if (!panels.length) return;

    pendingAdvances.forEach(function (message, key) {
      if (message.project !== activeProject()) { pendingAdvances.delete(key); return; }
      var source = submittedPanel(panels, message.step, message.sourceId);
      var following = message.order.slice(message.order.indexOf(message.step) + 1);
      var target;
      for (var i = 0; i < following.length && !target; i++) {
        target = panels.find(function (panel) { return panel.dataset.statusStep === following[i]; });
      }
      // The import view temporarily contains only inspection, until its result
      // determines which downstream controls apply. Other hidden branches are final.
      if (!target && following.length && message.step === "Input inspection" &&
          panels.every(function (panel) { return panel.dataset.statusStep === message.step; })) return;
      var moveFocus = source && source.contains(document.activeElement);
      setPanelOpen(source, false, message.project, message.sourceId);
      setPanelOpen(target, true, message.project);
      if (moveFocus) (target || source).querySelector("summary").focus();
      pendingAdvances.delete(key);
    });
  }

  $(document).on("change", "#project_id, #analysis", function () {
    pendingAdvances.clear();
  });
  function afterCardsRender() {
    if (!pendingAdvances.size || advanceFrame !== null) return;
    advanceFrame = window.requestAnimationFrame(function () {
      advanceFrame = null;
      advancePanels();
    });
  }
  $(document).on("shiny:value", function (event) {
    if (event.name === "run_step_cards") afterCardsRender();
  });
  $(document).on("shiny:bound", "#run_step_cards :input", afterCardsRender);
  $(document).on("shown.bs.tab", advancePanels);

  $(document).one("shiny:connected", function () {
    Shiny.addCustomMessageHandler("codespring-step-submitted", function (message) {
      if (message.project !== activeProject()) return;
      pendingAdvances.delete(message.step);
      var id = message.sourceId;
      var host = document.getElementById("run_step_cards");
      var panels = host ? Array.from(host.querySelectorAll("details.tool-panel[data-status-step]")) : [];
      var source = submittedPanel(panels, message.step, id);
      var moveFocus = source && source.contains(document.activeElement);
      setPanelOpen(source, false, message.project, id);
      if (moveFocus) source.querySelector("summary").focus();
    });
    Shiny.addCustomMessageHandler("codespring-step-complete", function (message) {
      var order = [].concat(message.order || []);
      if (message.project !== activeProject() || !order.includes(message.step)) return;
      pendingAdvances.set(message.step, {project: message.project, step: message.step,
        order: order, sourceId: message.sourceId});
      advancePanels();
    });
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
    var runCards = document.getElementById("run_step_cards");
    function syncRunPage() {
      var page = runCards.querySelector("[data-run-project]");
      if (!page) return;
      var analysis = document.getElementById("analysis").value;
      page.hidden = page.dataset.runAnalysis !== analysis || page.dataset.runProject !== activeProject();
    }
    // Discard the old view immediately, while Shiny resolves the new pipeline or project.
    $(document).on("change", "#analysis, #project_id", function () {
      syncRunPage();
      if (this.id === "analysis" && this.value !== "FetchNGS" && this.value !== "Sarek WGS") {
        $("#web_main_tabs a[data-value='Setup']").tab("show");
      }
    });
    new MutationObserver(syncRunPage).observe(runCards, {childList: true});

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
