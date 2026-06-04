/* ═══════════════════════════════════════════════════════════════
   ProbLab — script.js
   Continuous Probability Distributions — Simulation & Modeling
═══════════════════════════════════════════════════════════════ */

"use strict";

// ── Chart.js global defaults ──────────────────────────────────
Chart.defaults.color = '#7a8099';
Chart.defaults.borderColor = '#252a3a';
Chart.defaults.font.family = "'DM Sans', sans-serif";

/* ══════════════════════════════════════════════════════════════
   1. STATE
══════════════════════════════════════════════════════════════ */
const State = {
  sim: {
    dist: 'uniform',
    probType: 'less',
  },
  mod: {
    fit: 'uniform',
    data: [],
    bins: 15,
  }
};

/* ══════════════════════════════════════════════════════════════
   2. MATH HELPERS
══════════════════════════════════════════════════════════════ */

// ── Numerical integration (Simpson's rule) ───────────────────
function integrate(f, a, b, n = 1000) {
  if (a >= b) return 0;
  const h = (b - a) / n;
  let sum = f(a) + f(b);
  for (let i = 1; i < n; i++) {
    sum += (i % 2 === 0 ? 2 : 4) * f(a + i * h);
  }
  return (h / 3) * sum;
}

// ── clamp helper ──────────────────────────────────────────────
const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));

/* ══════════════════════════════════════════════════════════════
   3. DISTRIBUTION DEFINITIONS
   Each distribution exposes:
     pdf(x, params)
     cdf(x, params)   — can call integrate internally
     support(params)  — { lo, hi }
     formula          — LaTeX-like string
     title
══════════════════════════════════════════════════════════════ */

const Distributions = {

  // ── Uniform ────────────────────────────────────────────────
  uniform: {
    title: 'Uniform Distribution',
    formula: 'f(x) = 1/(b−a)  for  a ≤ x ≤ b',
    support(p) { return { lo: p.a - (p.b - p.a) * 0.15, hi: p.b + (p.b - p.a) * 0.15 }; },
    pdf(x, p) {
      if (p.a >= p.b) return 0;
      return (x >= p.a && x <= p.b) ? 1 / (p.b - p.a) : 0;
    },
    cdf(x, p) {
      if (p.a >= p.b) return 0;
      if (x < p.a) return 0;
      if (x > p.b) return 1;
      return (x - p.a) / (p.b - p.a);
    },
    getParams() {
      return {
        a: parseFloat(document.getElementById('u-a').value) || 0,
        b: parseFloat(document.getElementById('u-b').value) || 10,
      };
    }
  },

  // ── Triangular ─────────────────────────────────────────────
  triangular: {
    title: 'Triangular Distribution',
    formula: 'f(x) = 2(x−a)/[(b−a)(c−a)]  for  a ≤ x < c',
    support(p) { return { lo: p.a - (p.b - p.a) * 0.1, hi: p.b + (p.b - p.a) * 0.1 }; },
    pdf(x, p) {
      const { a, b, c } = p;
      if (a >= b || c < a || c > b) return 0;
      if (x < a || x > b) return 0;
      if (x < c) return 2 * (x - a) / ((b - a) * (c - a));
      if (x === c) return 2 / (b - a);
      return 2 * (b - x) / ((b - a) * (b - c));
    },
    cdf(x, p) {
      const { a, b, c } = p;
      if (a >= b || c < a || c > b) return 0;
      if (x <= a) return 0;
      if (x >= b) return 1;
      if (x <= c) return Math.pow(x - a, 2) / ((b - a) * (c - a));
      return 1 - Math.pow(b - x, 2) / ((b - a) * (b - c));
    },
    getParams() {
      return {
        a: parseFloat(document.getElementById('t-a').value) || 0,
        b: parseFloat(document.getElementById('t-b').value) || 10,
        c: parseFloat(document.getElementById('t-c').value) || 5,
      };
    }
  },

  // ── Linear (a.k.a. power-1 / triangular one-sided) ─────────
  linear: {
    title: 'Linear Distribution',
    formula: 'f(x) = 2(x−a)/(b−a)²  [ascending]',
    support(p) { return { lo: p.a - (p.b - p.a) * 0.1, hi: p.b + (p.b - p.a) * 0.1 }; },
    pdf(x, p) {
      const { a, b, dir } = p;
      if (a >= b || x < a || x > b) return 0;
      const range = b - a;
      return dir === 'asc'
        ? 2 * (x - a) / (range * range)
        : 2 * (b - x) / (range * range);
    },
    cdf(x, p) {
      const { a, b, dir } = p;
      if (a >= b) return 0;
      if (x <= a) return 0;
      if (x >= b) return 1;
      const range = b - a;
      return dir === 'asc'
        ? Math.pow(x - a, 2) / Math.pow(range, 2)
        : 1 - Math.pow(b - x, 2) / Math.pow(range, 2);
    },
    getParams() {
      return {
        a: parseFloat(document.getElementById('l-a').value) || 0,
        b: parseFloat(document.getElementById('l-b').value) || 10,
        dir: document.getElementById('l-dir').value || 'asc',
      };
    }
  },

  // ── Piecewise Uniform ──────────────────────────────────────
  piecewise: {
    title: 'Piecewise Distribution',
    formula: 'f(x) = hᵢ / (xᵢ₊₁ − xᵢ)  for each segment i (normalised)',
    support(p) {
      const xs = p.segs.map(s => s.x0).concat(p.segs.map(s => s.x1));
      const lo = Math.min(...xs);
      const hi = Math.max(...xs);
      const span = hi - lo;
      return { lo: lo - span * 0.1, hi: hi + span * 0.1 };
    },
    _norm(segs) {
      // normalise heights so total area = 1
      let total = segs.reduce((s, seg) => s + seg.h * (seg.x1 - seg.x0), 0);
      if (total === 0) total = 1;
      return segs.map(seg => ({ ...seg, hNorm: seg.h / total }));
    },
    pdf(x, p) {
      const segs = this._norm(p.segs);
      for (const s of segs) {
        if (x >= s.x0 && x <= s.x1) return s.hNorm;
      }
      return 0;
    },
    cdf(x, p) {
      const segs = this._norm(p.segs);
      let acc = 0;
      for (const s of segs) {
        if (x <= s.x0) break;
        const cover = Math.min(x, s.x1) - s.x0;
        acc += s.hNorm * cover;
      }
      return Math.min(acc, 1);
    },
    getParams() {
      const rows = document.querySelectorAll('#pw-segments .pw-row');
      const segs = [];
      rows.forEach(row => {
        const inputs = row.querySelectorAll('input');
        const x0 = parseFloat(inputs[0].value);
        const x1 = parseFloat(inputs[1].value);
        const h  = parseFloat(inputs[2].value);
        if (!isNaN(x0) && !isNaN(x1) && !isNaN(h) && x1 > x0 && h >= 0) {
          segs.push({ x0, x1, h });
        }
      });
      return { segs: segs.length ? segs : [{ x0: 0, x1: 10, h: 1 }] };
    }
  },

  // ── Normal ─────────────────────────────────────────────────
  normal: {
    title: 'Normal Distribution',
    formula: 'f(x) = (1/σ√2π) · exp(−(x−μ)²/2σ²)',
    support(p) {
      return { lo: p.mu - 4 * p.sigma, hi: p.mu + 4 * p.sigma };
    },
    pdf(x, p) {
      const z = (x - p.mu) / p.sigma;
      return Math.exp(-0.5 * z * z) / (p.sigma * Math.sqrt(2 * Math.PI));
    },
    cdf(x, p) {
      return jStat.normal.cdf(x, p.mu, p.sigma);
    },
    getParams() {
      return {
        mu: parseFloat(document.getElementById('n-mu').value) || 0,
        sigma: Math.max(0.01, parseFloat(document.getElementById('n-sigma').value) || 1),
      };
    }
  }
};

/* ══════════════════════════════════════════════════════════════
   4. PROBABILITY CALCULATOR
══════════════════════════════════════════════════════════════ */

function calcProb(dist, params, type) {
  const { pdf, cdf } = Distributions[dist];
  switch (type) {
    case 'less': {
      const x = parseFloat(document.getElementById('q-x-less').value);
      const p = cdf.call(Distributions[dist], x, params);
      return { value: p, x1: x, label: `P(X < ${x.toFixed(3)})` };
    }
    case 'greater': {
      const x = parseFloat(document.getElementById('q-x-greater').value);
      const p = 1 - cdf.call(Distributions[dist], x, params);
      return { value: p, x2: x, label: `P(X > ${x.toFixed(3)})` };
    }
    case 'between': {
      const a = parseFloat(document.getElementById('q-a').value);
      const b = parseFloat(document.getElementById('q-b').value);
      const p = cdf.call(Distributions[dist], b, params) - cdf.call(Distributions[dist], a, params);
      return { value: Math.max(0, p), xa: a, xb: b, label: `P(${a.toFixed(3)} < X < ${b.toFixed(3)})` };
    }
  }
}

/* ══════════════════════════════════════════════════════════════
   5. SIMULATION CHART
══════════════════════════════════════════════════════════════ */

let simChart = null;

function buildSimChart() {
  const ctx = document.getElementById('sim-chart').getContext('2d');
  simChart = new Chart(ctx, {
    type: 'line',
    data: { datasets: [] },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: { duration: 200 },
      plugins: {
        legend: { display: false },
        tooltip: {
          callbacks: {
            label: item => `f(x) = ${item.parsed.y.toFixed(5)}`
          }
        }
      },
      scales: {
        x: {
          type: 'linear',
          title: { display: true, text: 'x', color: '#7a8099' },
          grid: { color: '#1c2030' },
          ticks: { color: '#7a8099', maxTicksLimit: 10 }
        },
        y: {
          title: { display: true, text: 'f(x)', color: '#7a8099' },
          grid: { color: '#1c2030' },
          ticks: { color: '#7a8099' },
          min: 0
        }
      }
    }
  });
}

function updateSimChart() {
  const dist = State.sim.dist;
  const D = Distributions[dist];
  const params = D.getParams();
  const { lo, hi } = D.support(params);
  const N = 600;
  const step = (hi - lo) / N;
  const probResult = calcProb(dist, params, State.sim.probType);

  // Build x array
  const xs = Array.from({ length: N + 1 }, (_, i) => lo + i * step);

  // Main PDF data
  const pdfData = xs.map(x => ({ x, y: D.pdf(x, params) }));

  // Shade region
  let shadeData = [];
  if (probResult) {
    let x0shade, x1shade;
    if (State.sim.probType === 'less')    { x0shade = lo; x1shade = probResult.x1; }
    if (State.sim.probType === 'greater') { x0shade = probResult.x2; x1shade = hi; }
    if (State.sim.probType === 'between') { x0shade = probResult.xa; x1shade = probResult.xb; }
    shadeData = xs
      .filter(x => x >= x0shade && x <= x1shade)
      .map(x => ({ x, y: D.pdf(x, params) }));
  }

  simChart.data.datasets = [
    {
      label: 'PDF',
      data: pdfData,
      borderColor: '#00e5a0',
      borderWidth: 2.5,
      fill: false,
      pointRadius: 0,
      tension: 0.1,
      order: 1,
    },
    {
      label: 'Shaded region',
      data: shadeData,
      borderColor: 'rgba(124,106,247,0.8)',
      borderWidth: 1.5,
      backgroundColor: 'rgba(124,106,247,0.3)',
      fill: 'origin',
      pointRadius: 0,
      tension: 0.1,
      order: 0,
    }
  ];

  simChart.options.scales.x.min = lo;
  simChart.options.scales.x.max = hi;
  simChart.update();

  // Update UI
  document.getElementById('chart-title').textContent = D.title;
  document.getElementById('formula-bar').textContent = D.formula;
  if (probResult) {
    document.getElementById('result-label').innerHTML = probResult.label;
    document.getElementById('result-value').textContent =
      isNaN(probResult.value) ? '—' : probResult.value.toFixed(6);
  }
}

/* ══════════════════════════════════════════════════════════════
   6. DATA MODELING
══════════════════════════════════════════════════════════════ */

let histChart = null;

function buildHistChart() {
  const ctx = document.getElementById('hist-chart').getContext('2d');
  histChart = new Chart(ctx, {
    type: 'bar',
    data: { datasets: [] },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: { duration: 250 },
      plugins: {
        legend: {
          labels: { color: '#b0b8d0', boxWidth: 14, padding: 16 }
        },
        tooltip: {
          callbacks: {
            label: item => item.dataset.type === 'line'
              ? `f(x) = ${item.parsed.y.toFixed(5)}`
              : `Density: ${item.parsed.y.toFixed(5)}`
          }
        }
      },
      scales: {
        x: {
          type: 'linear',
          title: { display: true, text: 'x', color: '#7a8099' },
          grid: { color: '#1c2030' },
          ticks: { color: '#7a8099', maxTicksLimit: 10 }
        },
        y: {
          title: { display: true, text: 'Density', color: '#7a8099' },
          grid: { color: '#1c2030' },
          ticks: { color: '#7a8099' },
          min: 0
        }
      }
    }
  });
}

// ── Histogram builder ─────────────────────────────────────────
function buildHistogram(data, bins) {
  const lo = Math.min(...data);
  const hi = Math.max(...data);
  const w  = (hi - lo) / bins;
  const counts = new Array(bins).fill(0);
  data.forEach(v => {
    let b = Math.floor((v - lo) / w);
    if (b === bins) b = bins - 1;
    counts[b]++;
  });
  const n = data.length;
  const barData = counts.map((c, i) => ({
    x: lo + i * w + w / 2,
    y: c / (n * w),    // density
    width: w
  }));
  return { barData, lo, hi, w, counts, n };
}

/* ── Parameter estimation ─────────────────────────────────────

   Each estimator returns { params, formula }
   using method of moments or MLE.
*/

function fitUniform(data) {
  const a = Math.min(...data);
  const b = Math.max(...data);
  return {
    params: { a, b },
    formula: `f(x) = 1/(${b.toFixed(3)}−${a.toFixed(3)}) = ${(1/(b-a)).toFixed(5)}`,
    display: `a = ${a.toFixed(4)}\nb = ${b.toFixed(4)}`
  };
}

function fitTriangular(data) {
  // MOM: mode = 3·mean - a - b
  const a = Math.min(...data);
  const b = Math.max(...data);
  const mean = data.reduce((s, v) => s + v, 0) / data.length;
  let c = clamp(3 * mean - a - b, a, b);
  return {
    params: { a, b, c },
    formula: `a=${a.toFixed(3)}, b=${b.toFixed(3)}, c=${c.toFixed(3)}`,
    display: `a = ${a.toFixed(4)}\nb = ${b.toFixed(4)}\nc (mode) = ${c.toFixed(4)}`
  };
}

function fitLinear(data) {
  const a = Math.min(...data);
  const b = Math.max(...data);
  const mean = data.reduce((s, v) => s + v, 0) / data.length;
  // ascending: mean = (a + 2b)/3; descending: mean = (2a + b)/3
  const dir = mean > (a + b) / 2 ? 'asc' : 'desc';
  return {
    params: { a, b, dir },
    formula: `f(x) = 2(x−a)/(b−a)²  [${dir}]`,
    display: `a = ${a.toFixed(4)}\nb = ${b.toFixed(4)}\nDirection: ${dir === 'asc' ? 'Ascending' : 'Descending'}`
  };
}

function fitPiecewise(data, bins = 5) {
  const lo = Math.min(...data);
  const hi = Math.max(...data);
  const w  = (hi - lo) / bins;
  const counts = new Array(bins).fill(0);
  data.forEach(v => {
    let b = Math.floor((v - lo) / w);
    if (b === bins) b = bins - 1;
    counts[b]++;
  });
  const segs = counts.map((c, i) => ({
    x0: lo + i * w,
    x1: lo + (i + 1) * w,
    h: c / (data.length * w)
  }));
  return {
    params: { segs },
    formula: `${bins} equal-width segments, heights from empirical density`,
    display: segs.map((s, i) => `Seg ${i+1}: [${s.x0.toFixed(2)}, ${s.x1.toFixed(2)}]  h=${s.h.toFixed(5)}`).join('\n')
  };
}

function fitNormal(data) {
  const n = data.length;
  const mu = data.reduce((s, v) => s + v, 0) / n;
  const sigma = Math.sqrt(data.reduce((s, v) => s + (v - mu) ** 2, 0) / n);
  return {
    params: { mu, sigma: Math.max(0.001, sigma) },
    formula: `f(x) = (1/${sigma.toFixed(3)}√2π)·exp(−(x−${mu.toFixed(3)})²/2·${sigma.toFixed(3)}²)`,
    display: `μ = ${mu.toFixed(4)}\nσ = ${sigma.toFixed(4)}`
  };
}

const Fitters = { uniform: fitUniform, triangular: fitTriangular, linear: fitLinear, piecewise: fitPiecewise, normal: fitNormal };

/* ── Goodness-of-fit: chi-squared ─────────────────────────────*/
function goodnessOfFit(data, pdfFn, params, bins) {
  const { lo, hi, w, counts, n } = buildHistogram(data, bins);
  const expected = counts.map((_, i) => {
    const x0 = lo + i * w;
    const x1 = x0 + w;
    return n * integrate(x => pdfFn(x, params), x0, x1, 200);
  });
  let chi2 = 0;
  let df = 0;
  counts.forEach((obs, i) => {
    if (expected[i] >= 1) {
      chi2 += Math.pow(obs - expected[i], 2) / expected[i];
      df++;
    }
  });
  df = Math.max(df - 1, 1);
  const pval = 1 - jStat.chisquare.cdf(chi2, df);
  return { chi2: chi2.toFixed(3), df, pval: pval.toFixed(4) };
}

/* ── Main update function for modeling ───────────────────────*/
function updateModeling() {
  const data = State.mod.data;
  if (!data.length) return;

  const bins = parseInt(document.getElementById('hist-bins').value) || 15;
  State.mod.bins = bins;
  const fit  = State.mod.fit;

  // Build histogram
  const { barData, lo, hi, w } = buildHistogram(data, bins);

  // Fit distribution
  const fitter = Fitters[fit];
  const fitResult = fitter(data);
  const D = Distributions[fit];

  // Build PDF overlay line
  const span = hi - lo;
  const plo  = lo - span * 0.05;
  const phi  = hi + span * 0.05;
  const N    = 500;
  const step = (phi - plo) / N;
  const pdfLine = Array.from({ length: N + 1 }, (_, i) => {
    const x = plo + i * step;
    return { x, y: D.pdf(x, fitResult.params) };
  });

  // Goodness of fit
  const gof = goodnessOfFit(data, D.pdf.bind(D), fitResult.params, bins);

  // Update chart
  histChart.data.datasets = [
    {
      label: 'Histogram (density)',
      type: 'bar',
      data: barData.map(d => ({ x: d.x, y: d.y })),
      backgroundColor: 'rgba(0, 229, 160, 0.25)',
      borderColor: 'rgba(0, 229, 160, 0.7)',
      borderWidth: 1,
      barThickness: Math.max(1, (barData[0]?.width || 1) * 0.99),
      categoryPercentage: 1.0,
      barPercentage: 1.0,
    },
    {
      label: `Fitted ${fit} PDF`,
      type: 'line',
      data: pdfLine,
      borderColor: '#7c6af7',
      borderWidth: 2.5,
      pointRadius: 0,
      fill: false,
      tension: 0.1,
    }
  ];

  histChart.options.scales.x.min = plo;
  histChart.options.scales.x.max = phi;
  histChart.update();

  // Update info panels
  document.getElementById('est-params-content').innerHTML =
    fitResult.display.replace(/\n/g, '<br>');

  document.getElementById('fit-formula-bar').textContent = fitResult.formula;

  const chi2num = parseFloat(gof.chi2);
  let rating, ratingClass;
  if (gof.pval >= 0.1)      { rating = 'Good fit'; ratingClass = 'gof-good'; }
  else if (gof.pval >= 0.05) { rating = 'Acceptable fit'; ratingClass = 'gof-ok'; }
  else                       { rating = 'Poor fit'; ratingClass = 'gof-poor'; }

  document.getElementById('gof-content').innerHTML =
    `χ² = ${gof.chi2} &nbsp;|&nbsp; df = ${gof.df}<br>` +
    `p-value = ${gof.pval}<br>` +
    `<span class="${ratingClass}">${rating}</span><br>` +
    `<span style="font-size:0.75rem;color:var(--text-dim)">` +
    (parseFloat(gof.pval) >= 0.05
      ? `The ${fit} distribution fits the data reasonably well.`
      : `Consider trying a different distribution for a better fit.`) +
    `</span>`;

  document.getElementById('data-summary').textContent =
    `n = ${data.length} · min = ${Math.min(...data).toFixed(3)} · max = ${Math.max(...data).toFixed(3)} · mean = ${(data.reduce((s,v)=>s+v,0)/data.length).toFixed(3)}`;
}

/* ══════════════════════════════════════════════════════════════
   7. EVENT WIRING
══════════════════════════════════════════════════════════════ */

// ── Mode tabs ─────────────────────────────────────────────────
document.querySelectorAll('.tab-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
    const mode = btn.dataset.mode;
    document.querySelectorAll('.mode-section').forEach(s => s.classList.remove('active'));
    document.getElementById(`mode-${mode}`).classList.add('active');
  });
});

// ── Simulation: distribution buttons ─────────────────────────
document.querySelectorAll('.dist-btn[data-dist]').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.dist-btn[data-dist]').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
    State.sim.dist = btn.dataset.dist;

    // hide all param groups, show relevant
    document.querySelectorAll('.param-group').forEach(g => g.classList.add('hidden'));
    document.getElementById(`params-${State.sim.dist}`).classList.remove('hidden');

    updateSimChart();
  });
});

// ── Simulation: probability type buttons ─────────────────────
document.querySelectorAll('.prob-type-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.prob-type-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
    State.sim.probType = btn.dataset.type;

    document.querySelectorAll('.prob-inputs').forEach(el => el.classList.add('hidden'));
    document.getElementById(`prob-inputs-${State.sim.probType}`).classList.remove('hidden');

    updateSimChart();
  });
});

// ── Simulation: all numeric inputs auto-update ───────────────
document.getElementById('mode-simulation').addEventListener('input', () => {
  updateSimChart();
});

// ── Piecewise: add segment ────────────────────────────────────
document.getElementById('pw-add').addEventListener('click', () => {
  const container = document.getElementById('pw-segments');
  if (container.children.length >= 6) return;
  const row = document.createElement('div');
  row.className = 'pw-row';
  row.innerHTML = `
    <input type="number" placeholder="x₀" class="pw-x" value="0" step="0.5">
    <input type="number" placeholder="x₁" class="pw-x" value="1" step="0.5">
    <input type="number" placeholder="h"  class="pw-h" value="1" step="0.1" min="0">
  `;
  container.appendChild(row);
  // new inputs also trigger update
  row.querySelectorAll('input').forEach(inp => {
    inp.addEventListener('input', updateSimChart);
  });
  updateSimChart();
});

// ── Modeling: fit distribution selector ──────────────────────
document.querySelectorAll('.dist-btn[data-fit]').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.dist-btn[data-fit]').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
    State.mod.fit = btn.dataset.fit;
    updateModeling();
  });
});

// ── Modeling: bins change ─────────────────────────────────────
document.getElementById('hist-bins').addEventListener('input', updateModeling);

// ── Modeling: data tabs ───────────────────────────────────────
document.querySelectorAll('.data-tab-btn').forEach(btn => {
  btn.addEventListener('click', () => {
    document.querySelectorAll('.data-tab-btn').forEach(b => b.classList.remove('active'));
    btn.classList.add('active');
    const tab = btn.dataset.dtab;
    document.querySelectorAll('.data-tab-content').forEach(c => c.classList.add('hidden'));
    document.getElementById(`dtab-${tab}`).classList.remove('hidden');
  });
});

// ── Modeling: load manual data ────────────────────────────────
document.getElementById('btn-load-manual').addEventListener('click', () => {
  const raw = document.getElementById('manual-data').value;
  const parsed = raw.split(/[\s,;]+/).map(Number).filter(v => !isNaN(v) && isFinite(v));
  if (parsed.length < 5) {
    alert('Please enter at least 5 numeric values.');
    return;
  }
  State.mod.data = parsed;
  updateModeling();
});

// ── Modeling: CSV upload ──────────────────────────────────────
document.getElementById('csv-input').addEventListener('change', function () {
  const file = this.files[0];
  if (!file) return;
  document.getElementById('csv-filename').textContent = `📄 ${file.name}`;
  const reader = new FileReader();
  reader.onload = e => {
    const text = e.target.result;
    const parsed = text.split(/[\r\n,;\t]+/).map(Number).filter(v => !isNaN(v) && isFinite(v));
    if (parsed.length < 5) {
      alert('CSV must contain at least 5 numeric values.');
      return;
    }
    State.mod.data = parsed;
    updateModeling();
  };
  reader.readAsText(file);
});

/* ══════════════════════════════════════════════════════════════
   8. INIT
══════════════════════════════════════════════════════════════ */

function init() {
  buildSimChart();
  buildHistChart();
  updateSimChart();

  // Pre-load a sample dataset for modeling demo
  const sampleNormal = Array.from({ length: 200 }, () => {
    // Box-Muller
    const u1 = Math.random();
    const u2 = Math.random();
    return 5 + 1.5 * Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
  });
  State.mod.data = sampleNormal;
  document.getElementById('manual-data').value = sampleNormal.slice(0, 30).map(v => v.toFixed(2)).join(', ');
  updateModeling();
}

document.addEventListener('DOMContentLoaded', init);
