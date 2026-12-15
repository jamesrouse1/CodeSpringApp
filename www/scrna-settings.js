(function ($) {
  "use strict";
  const fields = {
    scrna_annotation_method: "method",
    scrna_marker_source: "marker_source",
    scrna_marker_assignment: "marker_assignment",
    scrna_reference_source: "reference_source",
    scrna_celltype_source: "celltype_source",
    scrna_annotation_name: "annotation_name",
    scrna_marker_file: "marker_file",
    scrna_reference_file: "reference_file",
    scrna_celltype_file: "celltype_file",
    scrna_find_cluster_markers: "find_cluster_markers",
    scrna_signature_source: "signature_source",
    scrna_signature_file: "signature_file",
    scrna_de_group_column: "de_group_column"
  };
  // The field changes immediately, while Shiny is rebuilding its checkboxes.
  function syncComparisonButton() {
    const button = document.getElementById("run_scrna_differential");
    if (!button) return;
    const field = document.getElementById("scrna_de_group_column");
    const groups = document.querySelector("#scrna_differential_settings_ui [data-scrna-comparison-field]");
    button.disabled = !field || !groups || groups.dataset.scrnaComparisonField !== field.value ||
      !groups.querySelector("#scrna_de_references input:checked") ||
      !groups.querySelector("#scrna_de_comparisons input:checked");
  }
  $(document).on("change shiny:bound", "#scrna_differential_settings_ui :input, #run_scrna_differential", syncComparisonButton);
  // A new Shiny input binding publishes a default too. Save edits made to a
  // mounted form, tagged with the project that owned it at the time of entry.
  $(document).on("change", "#scrna_annotation_settings_ui input, #scrna_signature_settings_ui input, #scrna_de_group_column", function () {
    const field = fields[this.name] || fields[this.id];
    const project = document.getElementById("project_id");
    if (!field || !project || !window.Shiny || (this.type === "radio" && !this.checked)) return;
    Shiny.setInputValue("scrna_setting_edit", {
      project: project.value,
      field: field,
      value: this.type === "checkbox" ? this.checked : this.value
    }, {priority: "event"});
  });
})(window.jQuery);
