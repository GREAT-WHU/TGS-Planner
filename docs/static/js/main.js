// TGS-Planner Project Page Interactions
document.addEventListener("DOMContentLoaded", () => {
  // Tab Groups (Method, Benchmarks, Quick Start)
  document.querySelectorAll("[data-tab-group]").forEach((group) => {
    const buttons = group.querySelectorAll(".tab-btn");
    const panels = group.querySelectorAll(".tab-panel");
    buttons.forEach((btn) => {
      btn.addEventListener("click", () => {
        const target = btn.dataset.tab;
        buttons.forEach((b) => b.classList.toggle("active", b === btn));
        panels.forEach((p) => p.classList.toggle("active", p.dataset.panel === target));
      });
    });
  });

  // Select any trial without loading another file.
  const film = document.getElementById("field-trials");
  const chapter = document.getElementById("trial-chapter");
  const starts = Array.from(chapter.options, (item) => Number(item.value));
  chapter.addEventListener("change", () => {
    film.currentTime = Number(chapter.value);
    film.focus({ preventScroll: true });
    film.play().catch(() => {
      // The viewer can use the native controls if the browser blocks playback.
    });
  });
  const updateScene = () => {
    if (document.activeElement === chapter) return;
    const next = starts.findIndex((start) => start > film.currentTime + 0.001);
    chapter.selectedIndex = next < 0 ? starts.length - 1 : next - 1;
  };
  chapter.addEventListener("blur", updateScene);
  film.addEventListener("timeupdate", updateScene);

  // Copy Code / BibTeX Buttons
  document.querySelectorAll("[data-copy-target]").forEach((btn) => {
    btn.addEventListener("click", async () => {
      const el = document.getElementById(btn.dataset.copyTarget);
      if (!el) return;
      const text = el.innerText.trim();
      try {
        await navigator.clipboard.writeText(text);
        const orig = btn.textContent;
        btn.textContent = "Copied!";
        setTimeout(() => (btn.textContent = orig), 1600);
      } catch {
        const ta = document.createElement("textarea");
        ta.value = text;
        document.body.appendChild(ta);
        ta.select();
        document.execCommand("copy");
        document.body.removeChild(ta);
        const orig = btn.textContent;
        btn.textContent = "Copied!";
        setTimeout(() => (btn.textContent = orig), 1600);
      }
    });
  });

  // Image Zoom Lightbox
  const lightbox = document.getElementById("lightbox");
  const lightboxImg = document.getElementById("lightbox-img");
  if (lightbox && lightboxImg) {
    document.querySelectorAll(".zoomable").forEach((img) => {
      img.addEventListener("click", () => {
        lightboxImg.src = img.src;
        lightboxImg.alt = img.alt || "";
        lightbox.classList.add("open");
      });
    });
    lightbox.addEventListener("click", () => lightbox.classList.remove("open"));
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") lightbox.classList.remove("open");
    });
  }
});
