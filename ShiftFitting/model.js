/* Numerical model only: no DOM access. */
(function (root, factory) {
  "use strict";
  const api = factory(typeof module === "object" && module.exports
    ? require("../TeachingTools/statistics.js") : root.Astro);
  if (typeof module === "object" && module.exports) module.exports = api;
  else root.ShiftModel = api;
})(typeof globalThis !== "undefined" ? globalThis : this, function (Astro) {
  "use strict";
  const { check, createRng } = Astro;
  const Z95 = 1.959963984540054;
  const grid = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
  const sum = a => a.reduce((s, v) => s + v, 0);
  const mean = a => sum(a) / a.length;

  function validateData(c) {
    check(["linear", "gaussian", "poissonian", "gamma"].includes(c.family), "Choose a supported experiment family.");
    check(["constant", "linear", "log-linear"].includes(c.noise), "Choose a supported noise model.");
    check(Number.isInteger(c.seed) && c.seed >= 0 && c.seed <= 2147483647, "Seed must be an integer from 0 to 2147483647.");
    check(Number.isInteger(c.samples) && c.samples >= (c.family === "gaussian" ? 3 : 2) && c.samples <= 10000,
      `Use ${c.family === "gaussian" ? 3 : 2}–10000 x samples; fewer cannot identify this fit.`);
    check(Number.isInteger(c.repeats) && c.repeats >= 1 && c.repeats <= 10000, "Use 1–10000 noise realisations.");
    check(Number.isFinite(c.xmin) && Number.isFinite(c.xmax) && c.xmin >= -10 && c.xmax <= 10 && c.xmin < c.xmax,
      "The sampling range must increase and lie within −10 to 10.");
    check(Number.isFinite(c.noiseMin) && Number.isFinite(c.noiseMax) && c.noiseMin >= -3 && c.noiseMax <= 1 && c.noiseMin <= c.noiseMax,
      "Log10 noise-scale endpoints must be ordered, within −3 to 1.");
    check(c.samples * c.repeats <= 1000000, "Too much stored data: reduce x samples or noise realisations (maximum 1,000,000 observations).");
    return c;
  }

  function poissonSampler(lambda, rng) {
    check(Number.isFinite(lambda) && lambda > 0 && lambda <= 1e8,
      "Poisson means must not exceed 100,000,000 counts per observation. Increase the noise scale or reduce the x range.");
    if (lambda < 30) return () => {
      const limit = Math.exp(-lambda);
      let product = 1, k = -1;
      do { product *= rng.uniform(); k++; } while (product > limit);
      return k;
    };
    // Hoermann's transformed rejection sampler; no Gaussian approximation.
    const b = .931 + 2.53 * Math.sqrt(lambda), a = -.059 + .02483 * b;
    const inverseAlpha = 1.1239 + 1.1328 / (b - 3.4), vr = .9277 - 3.6224 / (b - 2);
    const logLambda = Math.log(lambda);
    return () => {
      for (;;) {
        const u = rng.uniform() - .5, v = rng.uniform(), us = .5 - Math.abs(u);
        const k = Math.floor((2 * a / us + b) * u + lambda + .43);
        if (k < 0 || (us < .013 && v > us)) continue;
        if (us >= .07 && v <= vr) return k;
        if (Math.log(v * inverseAlpha / (a / (us * us) + b))
          <= -lambda + k * logLambda - Astro.logGamma(k + 1)) return k;
      }
    };
  }

  function createData(config) {
    const c = { ...validateData(config) }, rng = createRng(c.seed);
    const x = grid(c.xmin, c.xmax, c.samples);
    const truth = predict(x, { shift: 0, amplitude: 1 }, 1, c.family);
    const lo = 10 ** c.noiseMin, hi = 10 ** c.noiseMax;
    const scale = x.map((_, i) => {
      const t = i / (x.length - 1);
      return c.noise === "constant" ? (lo + hi) / 2
        : c.noise === "linear" ? lo + t * (hi - lo) : 10 ** (c.noiseMin + t * (c.noiseMax - c.noiseMin));
    });
    const exposure = c.family === "poissonian" ? scale.map(s => 1 / (s * s)) : null;
    const shape = c.family === "gamma" ? scale.map(s => 1 / (s * s)) : null;
    if (shape) check(shape.every(k => k >= .05),
      "Gamma relative noise must not exceed √20 (log10 scale ≤ 0.6505), so positive draws remain numerically resolved.");
    const sigma = truth.map((mu, i) => c.family === "poissonian" ? Math.sqrt(mu / exposure[i])
      : c.family === "gamma" ? mu / Math.sqrt(shape[i]) : scale[i]);
    const draws = exposure ? truth.map((mu, i) => poissonSampler(exposure[i] * mu, rng)) : null;
    const observations = Array.from({ length: c.repeats }, () => truth.map((mu, i) => {
      if (draws) return draws[i]() / exposure[i];
      if (!shape) return mu + sigma[i] * rng.normal();
      const value = rng.gamma(shape[i], shape[i] / mu);
      check(Number.isFinite(value) && value > 0, "A Gamma draw is numerically unresolved. Reduce the relative noise or x range.");
      return value;
    }));
    return { config: c, x, truth, scale, sigma, exposure, shape, observations };
  }

  function weights(sigma, kind) {
    check(["equal", "known"].includes(kind), "Unknown fitting objective.");
    check(sigma.length > 0 && sigma.every(s => Number.isFinite(s) && s > 0), "All observation SDs must be positive and finite.");
    return sigma.map(s => kind === "known" ? 1 / (s * s) : 1);
  }

  function validateFit(x, y, sigma, w, width, family) {
    check(["linear", "gaussian", "poissonian", "gamma"].includes(family), "Unsupported fitted model.");
    check(x.length === y.length && x.length === sigma.length && x.length === w.length && x.length >= (family === "gaussian" ? 3 : 2),
      "Fit vectors have incompatible lengths or too few observations.");
    check([x, y, sigma, w].every(a => a.every(Number.isFinite)) && sigma.every(s => s > 0) && w.every(v => v > 0),
      "Fit observations, positive SDs and positive weights must be finite.");
    check(Number.isFinite(width) && width > 0, "The model width / slope must be positive.");
    check(x[0] < x[x.length - 1] && x.every((v, i) => i === 0 || v > x[i - 1]), "x positions must increase strictly.");
  }

  function linearFit(x, y, sigma, w, slope) {
    const sw = sum(w);
    const shift = sum(y.map((v, i) => w[i] * (v - slope * x[i]))) / sw;
    const se = Math.sqrt(sum(w.map((v, i) => (v * sigma[i]) ** 2))) / sw;
    return { shift, amplitude: null, se, amplitudeSE: null, boundary: false, uncertainty: "Exact conditional on slope and fixed weights" };
  }

  // Profile the unrestricted amplitude analytically, then search all resolved
  // centroid peaks. Scaling the template avoids tail underflow.
  function gaussianFit(x, y, sigma, w, width) {
    const lo = x[0], hi = x[x.length - 1];
    function profile(mu) {
      const logs = x.map(v => -0.5 * ((v - mu) / width) ** 2);
      const peak = Math.max(...logs);
      const g = logs.map(v => Math.exp(v - peak));
      let gg = 0, yg = 0;
      for (let i = 0; i < x.length; i++) { gg += w[i] * g[i] * g[i]; yg += w[i] * y[i] * g[i]; }
      return { mu, score: yg * yg / gg, scaledA: yg / gg, peak, g };
    }
    const count = Math.max(49, Math.ceil((hi - lo) / (width * 0.6)) + 1);
    const scan = grid(lo, hi, count).map(profile);
    let best = scan.reduce((a, b) => a.score >= b.score ? a : b);
    const ratio = (Math.sqrt(5) - 1) / 2;
    for (let i = 1; i < count - 1; i++) {
      if (scan[i].score < scan[i - 1].score || scan[i].score < scan[i + 1].score) continue;
      let a = scan[i - 1].mu, b = scan[i + 1].mu;
      let left = profile(b - ratio * (b - a)), right = profile(a + ratio * (b - a));
      for (let k = 0; k < 48; k++) {
        if (left.score > right.score) {
          b = right.mu; right = left; left = profile(b - ratio * (b - a));
        } else {
          a = left.mu; left = right; right = profile(a + ratio * (b - a));
        }
      }
      for (const candidate of [left, right]) if (candidate.score > best.score) best = candidate;
    }
    const amplitude = best.scaledA * Math.exp(-best.peak) * width * Math.sqrt(2 * Math.PI);
    check(Number.isFinite(amplitude), "The Gaussian amplitude is numerically unidentifiable on this x grid. Increase sampling or model width.");
    const fitted = best.g.map(g => best.scaledA * g);
    const boundary = Math.min(best.mu - lo, hi - best.mu) <= 1e-6 * (hi - lo);
    // Implicit differentiation of the score includes the residual-curvature
    // term. J'WJ alone is not the local Hessian for a misspecified width.
    let h00 = 0, h01 = 0, h11 = 0, b00 = 0, b01 = 0, b11 = 0;
    for (let i = 0; i < x.length; i++) {
      const t = (x[i] - best.mu) / (width * width), g = best.g[i];
      const j0 = fitted[i] * t, j1 = g, r = y[i] - fitted[i];
      h00 += w[i] * (j0 * j0 - r * fitted[i] * (t * t - 1 / (width * width)));
      h01 += w[i] * (j0 * j1 - r * g * t);
      h11 += w[i] * j1 * j1;
      const v = (w[i] * sigma[i]) ** 2;
      b00 += v * j0 * j0; b01 += v * j0 * j1; b11 += v * j1 * j1;
    }
    const det = h00 * h11 - h01 * h01;
    let se = null, amplitudeSE = null;
    const regular = !boundary && h00 > 0 && det > 1e-10 * h00 * h11;
    if (regular) {
      const varMu = (h11 * h11 * b00 - 2 * h11 * h01 * b01 + h01 * h01 * b11) / (det * det);
      const varA = (h01 * h01 * b00 - 2 * h00 * h01 * b01 + h00 * h00 * b11) / (det * det);
      if (varMu >= 0 && varA >= 0 && Number.isFinite(varMu) && Number.isFinite(varA)) {
        se = Math.sqrt(varMu);
        amplitudeSE = Math.sqrt(varA) * Math.exp(-best.peak) * width * Math.sqrt(2 * Math.PI);
      }
    }
    return { shift: best.mu, amplitude, se, amplitudeSE, boundary,
      uncertainty: boundary ? "Centroid at search boundary: no symmetric interval"
        : se === null ? "Singular / nonregular fit: uncertainty unavailable" : "Local noise propagation, conditional on width and fixed weights" };
  }

  function positiveFit(x, y, sigma, slope, family, design) {
    check(y.every(v => family === "poissonian" ? v >= 0 : v > 0),
      "Poisson rates must be nonnegative; Gamma responses must be positive.");
    const { weighting = "known" } = design;
    check(["known", "equal"].includes(weighting), "Unknown fitting objective.");
    const g = x.map(v => Math.exp(slope * v));
    let coefficients;
    if (weighting === "equal") {
      const gg = sum(g.map(v => v * v));
      coefficients = g.map(v => v / gg);
    } else {
      const precision = family === "poissonian" ? design.exposure : design.shape;
      check(Array.isArray(precision) && precision.length === x.length && precision.every(v => Number.isFinite(v) && v > 0),
        `Known ${family === "poissonian" ? "exposures" : "Gamma shapes"} are required for likelihood fitting.`);
      const denominator = family === "poissonian" ? sum(g.map((v, i) => precision[i] * v)) : sum(precision);
      coefficients = g.map((v, i) => family === "poissonian" ? precision[i] / denominator : precision[i] / (v * denominator));
    }
    // At fixed slope, each amplitude estimator is linear in the responses.
    const amplitude = sum(y.map((v, i) => coefficients[i] * v));
    const amplitudeSE = Math.sqrt(sum(coefficients.map((v, i) => (v * sigma[i]) ** 2)));
    const boundary = amplitude === 0;
    return { shift: boundary ? null : Math.log(amplitude), amplitude, amplitudeSE,
      se: boundary ? null : amplitudeSE / amplitude, boundary,
      uncertainty: boundary ? "Zero total counts: amplitude 0; log-intercept tends to −∞, with no symmetric interval"
        : "Exact amplitude SD; local log-intercept SD, conditional on slope and generating variances" };
  }

  function fit(x, y, sigma, width, family, w, design = {}) {
    validateFit(x, y, sigma, w, width, family);
    if (family === "linear") return linearFit(x, y, sigma, w, width);
    if (family === "gaussian") return gaussianFit(x, y, sigma, w, width);
    return positiveFit(x, y, sigma, width, family, design);
  }

  function predict(x, fitted, width, family) {
    return x.map(t => family === "linear" ? width * t + fitted.shift
      : family === "gaussian" ? fitted.amplitude * Astro.normalPdf(t, fitted.shift, width) : fitted.amplitude * Math.exp(width * t));
  }

  function summarize(fits, reference) {
    const values = fits.map(f => f.shift).filter(Number.isFinite), m = values.length ? mean(values) : null;
    const sd = values.length > 1 ? Math.sqrt(sum(values.map(v => (v - m) ** 2)) / (values.length - 1)) : null;
    const intervals = fits.filter(f => Number.isFinite(f.shift) && Number.isFinite(f.se));
    const coverage = centre => intervals.length && Number.isFinite(centre)
      ? intervals.filter(f => Math.abs(f.shift - centre) <= Z95 * f.se).length / intervals.length : null;
    return { mean: m, sd, mcse: sd === null ? null : sd / Math.sqrt(values.length), finiteCount: values.length,
      reference: reference.shift, referenceSE: reference.se, coverageTruth: coverage(0),
      coverageReference: coverage(reference.shift), intervalCount: intervals.length,
      boundaryCount: fits.filter(f => f.boundary).length };
  }

  function compare(data, settings) {
    const { widthMin, widthMax, models, weighting } = settings;
    check(Number.isInteger(models) && models >= 2 && models <= 8, "Use 2–8 fitted models.");
    check(Number.isFinite(widthMin) && Number.isFinite(widthMax) && widthMin >= 0.1 && widthMax <= 1.9 && widthMin <= widthMax,
      "Model slope / width endpoints must be ordered, within 0.1–1.9.");
    const widths = grid(widthMin, widthMax, models), family = data.config.family;
    const cost = data.x.length * data.observations.length * models *
      (family === "gaussian" ? Math.max(49, Math.ceil((data.config.xmax - data.config.xmin) / (widthMin * 0.6)) + 1) + 100 : 1);
    check(cost <= 60000000, "This combination exceeds the browser fitting budget. Reduce samples, realisations, models, or widen the Gaussian template (no data were thinned).");
    const w = weights(data.sigma, weighting);
    const design = { exposure: data.exposure, shape: data.shape, weighting };
    const run = (y, width) => fit(data.x, y, data.sigma, width, family, w, design);
    return widths.map(width => {
      const reference = run(data.truth, width);
      const fits = data.observations.map(y => run(y, width));
      return { width, reference, fits, summary: summarize(fits, reference) };
    });
  }

  function histogram(values, bins = 36) {
    check(values.length > 0 && values.every(Number.isFinite), "Histogram needs finite fitted shifts.");
    const [lo, hi] = values.reduce(([a, b], v) => [Math.min(a, v), Math.max(b, v)], [-0.2, 0.2]);
    const step = (hi - lo) / bins;
    const counts = Array(bins).fill(0);
    for (const value of values) counts[Math.min(bins - 1, Math.floor((value - lo) / step))]++;
    return { lo, hi, step, points: counts.map((n, i) => [lo + (i + 0.5) * step, n / (values.length * step)]) };
  }

  // Paired groups share each realisation. Regress group means and propagate
  // whole-realisation slopes, rather than pretending all groups independent.
  function biasTrend(groups) {
    check(groups.length >= 2 && groups[0].fits.length >= 2, "Trend bands need two models and two realisations.");
    const widths = groups.map(g => g.width), xm = mean(widths), ss = sum(widths.map(v => (v - xm) ** 2));
    check(ss > 0, "Trend bands require distinct model parameters.");
    const rows = groups[0].fits.map((_, j) => {
      const values = groups.map(g => g.fits[j].shift);
      if (!values.every(Number.isFinite)) return null;
      const interceptAtMean = mean(values);
      const slope = sum(values.map((v, i) => (widths[i] - xm) * v)) / ss;
      return { interceptAtMean, slope };
    }).filter(row => row !== null);
    check(rows.length >= 2, "Trend bands need two finite paired realisations.");
    const x = grid(Math.min(...widths), Math.max(...widths), 120);
    return x.map(v => {
      const predictions = rows.map(r => r.interceptAtMean + r.slope * (v - xm));
      const m = mean(predictions), sd = Math.sqrt(sum(predictions.map(p => (p - m) ** 2)) / (rows.length - 1));
      return { x: v, mean: m, meanSE: sd / Math.sqrt(rows.length), sd };
    });
  }

  return { Z95, grid, validateData, createData, weights, fit, predict, summarize, compare, histogram, biasTrend };
});
