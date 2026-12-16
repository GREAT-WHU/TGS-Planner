// TGS-Planner Project Page Interactions
document.addEventListener("DOMContentLoaded", () => {
  // 1. Tab Groups (Method, Benchmarks, Quick Start)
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

  // 2. Real-World Video Gallery Filter
  const filterBtns = document.querySelectorAll("[data-video-filter]");
  const videoCards = document.querySelectorAll(".video-card");
  filterBtns.forEach((btn) => {
    btn.addEventListener("click", () => {
      const cat = btn.dataset.videoFilter;
      filterBtns.forEach((b) => b.classList.toggle("active", b === btn));
      videoCards.forEach((card) => {
        const tags = (card.dataset.tags || "").split(" ");
        const show = cat === "all" || tags.includes(cat);
        card.classList.toggle("hidden", !show);
        if (!show) {
          const vid = card.querySelector("video");
          if (vid && !vid.paused) vid.pause();
        }
      });
    });
  });

  // 3. Copy Code / BibTeX Buttons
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

  // 4. Image Zoom Lightbox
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
