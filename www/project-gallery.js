(function ($) {
  "use strict";
  $(document).on("click", "button[data-project-id]", function () {
    if (window.Shiny) Shiny.setInputValue("open_existing_project", this.dataset.projectId, {priority: "event"});
  });
  $(document).on("click", "button[data-project-action]", function () {
    var button = document.getElementById(this.dataset.projectAction);
    if (button) button.click();
  });
  $(document).on("input", "#project_gallery_search", function () {
    var query = this.value.toLowerCase().trim();
    var visible = 0;
    document.querySelectorAll(".project-gallery-card").forEach(function (card) {
      card.hidden = !card.dataset.projectSearch.includes(query);
      if (!card.hidden) visible++;
    });
    var empty = document.getElementById("project_gallery_empty");
    if (empty) empty.hidden = visible > 0;
  });
})(window.jQuery);
