try { var t = localStorage.getItem("ef-theme"); if (t === "light" || t === "dark") document.documentElement.dataset.theme = t; } catch (e) {}
