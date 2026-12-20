const CATEGORY_RULES = [
  { pattern: /^radial_growth/, label: "菌丝生长" },
  { pattern: /^soil CFU/, label: "土壤定殖" },
  { pattern: /^adult_longevity/, label: "成虫寿命" },
  { pattern: /^spodoptera_eggs/, label: "斜纹夜蛾繁殖" },
  { pattern: /^aphid_offspring/, label: "蚜虫繁殖" },
  { pattern: /^log-rank/, label: "存活曲线" },
  { pattern: /^transcriptome/, label: "转录组清单" },
];

const state = {
  comparison: [],
  status: "ALL",
  category: "ALL",
  query: "",
};

const elements = {};

function categoryFor(resultId) {
  const found = CATEGORY_RULES.find((rule) => rule.pattern.test(resultId));
  return found ? found.label : "其他";
}

function formatValue(value) {
  if (value === null || value === undefined || Number.isNaN(Number(value))) {
    return "—";
  }
  const number = Number(value);
  const absolute = Math.abs(number);
  if (absolute >= 1000) {
    return number.toLocaleString("zh-CN", {
      maximumFractionDigits: absolute >= 10000 ? 0 : 1,
    });
  }
  if (absolute >= 100) {
    return number.toFixed(1);
  }
  if (absolute >= 1) {
    return number.toFixed(2);
  }
  if (absolute >= 0.001) {
    return number.toFixed(4);
  }
  return number.toExponential(2);
}

function escapeHtml(value) {
  return String(value)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#039;");
}

function createStatusPill(status) {
  const isMatch = status === "MATCH";
  return `<span class="status-pill ${isMatch ? "match" : "mismatch"}">
    <span aria-hidden="true">${isMatch ? "●" : "▲"}</span>
    ${isMatch ? "一致" : "不一致"}
  </span>`;
}

function updateDashboard(data) {
  const { total, match, mismatch } = data.status_counts;
  const percent = Math.round((match / total) * 100);
  elements.heroMatched.textContent = match;
  elements.heroTotal.textContent = total;
  elements.legendMatch.textContent = match;
  elements.legendMismatch.textContent = mismatch;
  elements.donutPercent.textContent = `${percent}%`;
  elements.statusDonut.style.background =
    `conic-gradient(var(--green) 0 ${percent}%, var(--red-soft) ${percent}% 100%)`;

  const grouped = new Map();
  for (const row of data.comparison) {
    const category = categoryFor(row.result_id);
    if (!grouped.has(category)) {
      grouped.set(category, { total: 0, match: 0, mismatch: 0 });
    }
    const counts = grouped.get(category);
    counts.total += 1;
    counts[row.status === "MATCH" ? "match" : "mismatch"] += 1;
  }

  const ordered = [...grouped.entries()].sort((a, b) => {
    const mismatchDifference = b[1].mismatch - a[1].mismatch;
    return mismatchDifference !== 0 ? mismatchDifference : b[1].total - a[1].total;
  });

  elements.categoryBreakdown.innerHTML = ordered
    .map(([label, counts]) => {
      const matchPercent = Math.round((counts.match / counts.total) * 100);
      return `<div class="breakdown-row">
        <span class="breakdown-label">${escapeHtml(label)}</span>
        <div class="breakdown-track" aria-hidden="true">
          <span class="breakdown-fill" style="width:${matchPercent}%"></span>
        </div>
        <span class="breakdown-count">${counts.match}/${counts.total} 一致 · ${counts.mismatch} 项偏差</span>
      </div>`;
    })
    .join("");
}

function populateCategoryFilter(comparison) {
  const categories = [...new Set(comparison.map((row) => categoryFor(row.result_id)))].sort(
    (a, b) => a.localeCompare(b, "zh-CN"),
  );
  elements.categoryFilter.innerHTML =
    '<option value="ALL">全部类型</option>' +
    categories
      .map((category) => `<option value="${escapeHtml(category)}">${escapeHtml(category)}</option>`)
      .join("");
}

function filteredRows() {
  const normalizedQuery = state.query.trim().toLowerCase();
  return state.comparison.filter((row) => {
    const category = categoryFor(row.result_id);
    const matchesStatus = state.status === "ALL" || row.status === state.status;
    const matchesCategory = state.category === "ALL" || category === state.category;
    const haystack = `${row.result_id} ${row.source || ""} ${row.note || ""} ${category}`.toLowerCase();
    const matchesQuery = !normalizedQuery || haystack.includes(normalizedQuery);
    return matchesStatus && matchesCategory && matchesQuery;
  });
}

function renderTable() {
  const rows = filteredRows().sort((a, b) => {
    if (a.status !== b.status) {
      return a.status === "MISMATCH" ? -1 : 1;
    }
    return categoryFor(a.result_id).localeCompare(categoryFor(b.result_id), "zh-CN");
  });
  elements.resultCount.textContent = `显示 ${rows.length} / ${state.comparison.length} 项`;

  if (rows.length === 0) {
    elements.comparisonBody.innerHTML =
      '<tr><td colspan="5" class="loading-cell">没有符合当前筛选条件的结果。</td></tr>';
    return;
  }

  elements.comparisonBody.innerHTML = rows
    .map((row) => {
      const relative = Number(row.relative_difference);
      const relativeText = Number.isFinite(relative)
        ? `${(relative * 100).toFixed(relative < 0.01 ? 2 : 1)}%`
        : "—";
      const note = row.note
        ? `<small class="row-note">${escapeHtml(row.note)}</small>`
        : "";
      return `<tr>
        <td class="metric-name">
          ${escapeHtml(row.result_id)}
          ${note}
        </td>
        <td>${formatValue(row.published_value)}</td>
        <td>${formatValue(row.reproduced_value)}</td>
        <td>${relativeText}</td>
        <td>${createStatusPill(row.status)}</td>
      </tr>`;
    })
    .join("");
}

function bindControls() {
  elements.statusFilter.addEventListener("change", (event) => {
    state.status = event.target.value;
    renderTable();
  });
  elements.categoryFilter.addEventListener("change", (event) => {
    state.category = event.target.value;
    renderTable();
  });
  elements.comparisonSearch.addEventListener("input", (event) => {
    state.query = event.target.value;
    renderTable();
  });
}

function applyTheme(theme) {
  document.documentElement.dataset.theme = theme;
  try {
    localStorage.setItem("reproduction-theme", theme);
  } catch {
    // Local storage may be disabled.
  }
}

function initTheme() {
  let saved = null;
  try {
    saved = localStorage.getItem("reproduction-theme");
  } catch {
    // Local storage may be disabled.
  }
  const preferredDark = window.matchMedia("(prefers-color-scheme: dark)").matches;
  applyTheme(saved || (preferredDark ? "dark" : "light"));
  elements.themeToggle.addEventListener("click", () => {
    const current = document.documentElement.dataset.theme;
    applyTheme(current === "dark" ? "light" : "dark");
  });
}

async function init() {
  elements.heroMatched = document.querySelector("#hero-matched");
  elements.heroTotal = document.querySelector("#hero-total");
  elements.legendMatch = document.querySelector("#legendMatch");
  elements.legendMismatch = document.querySelector("#legendMismatch");
  elements.donutPercent = document.querySelector("#donutPercent");
  elements.statusDonut = document.querySelector("#statusDonut");
  elements.categoryBreakdown = document.querySelector("#categoryBreakdown");
  elements.categoryFilter = document.querySelector("#categoryFilter");
  elements.statusFilter = document.querySelector("#statusFilter");
  elements.comparisonSearch = document.querySelector("#comparisonSearch");
  elements.resultCount = document.querySelector("#resultCount");
  elements.comparisonBody = document.querySelector("#comparisonBody");
  elements.themeToggle = document.querySelector("#themeToggle");

  initTheme();
  bindControls();

  try {
    const response = await fetch("outputs/web_data.json", { cache: "no-store" });
    if (!response.ok) {
      throw new Error(`HTTP ${response.status}`);
    }
    const data = await response.json();
    state.comparison = data.comparison;
    updateDashboard(data);
    populateCategoryFilter(data.comparison);
    renderTable();
  } catch (error) {
    console.error("Unable to load reproduction data:", error);
    elements.resultCount.textContent = "结果数据载入失败";
    elements.comparisonBody.innerHTML = `<tr>
      <td colspan="5" class="loading-cell">
        无法载入 outputs/web_data.json。请在仓库根目录通过本地 HTTP 服务打开网站，
        或直接下载 <a href="outputs/published_vs_reproduced.csv">CSV 对照表</a>。
      </td>
    </tr>`;
    elements.categoryBreakdown.innerHTML =
      '<p class="loading-cell">分类统计载入失败，请刷新页面重试。</p>';
  }
}

document.addEventListener("DOMContentLoaded", init);
