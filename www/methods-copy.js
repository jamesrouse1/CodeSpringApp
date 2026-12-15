document.addEventListener("click", async (event) => {
  const button = event.target.closest("#copy_methods_draft");
  if (!button) return;
  const draft = document.getElementById("methods_draft_text");
  const feedback = document.getElementById("methods_copy_feedback");
  if (!draft || !feedback) return;

  if (window.isSecureContext && navigator.clipboard) {
    try {
      await navigator.clipboard.writeText(draft.value);
      feedback.textContent = "Copied";
      return;
    } catch {
      // The browser may deny clipboard access for this session.
    }
  }

  draft.hidden = false;
  draft.focus();
  draft.select();
  try {
    if (document.execCommand("copy")) {
      draft.hidden = true;
      button.focus({ preventScroll: true });
      feedback.textContent = "Copied";
      return;
    }
  } catch {
    // Keep the text selected so users can copy it manually.
  }
  feedback.textContent = "Text selected. Use your keyboard to copy it.";
});
