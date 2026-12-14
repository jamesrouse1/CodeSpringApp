(function ($) {
  "use strict";
  $(function () {
    var timer = null;
    var indicator = document.createElement("div");
    indicator.className = "csl-loading-feedback";
    indicator.hidden = true;
    indicator.setAttribute("role", "status");
    indicator.setAttribute("aria-live", "polite");
    indicator.innerHTML = '<span class="csl-loading-track" aria-hidden="true"></span><span>Updating view…</span>';
    document.body.appendChild(indicator);
    function clear() {
      window.clearTimeout(timer);
      timer = null;
      indicator.hidden = true;
    }
    $(document).on("shiny:busy", function () {
      if (timer !== null) return;
      timer = window.setTimeout(function () { indicator.hidden = false; }, 600);
    });
    $(document).on("shiny:idle shiny:disconnected", clear);
  });
})(window.jQuery);
