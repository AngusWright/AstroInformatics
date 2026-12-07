"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const Astro = require("../TeachingTools/statistics.js");
const M = require("./model.js");
const config = overrides => ({
  family: "gaussian", noise: "log-linear", seed: 666, samples: 81, repeats: 12,
  xmin: -4, xmax: 4, noiseMin: -2, noiseMax: -1, ...overrides
});
const settings = overrides => ({
  widthMin: .9, widthMax: 1.1, models: 3, weighting: "known", ...overrides
});
const close = (actual, expected, tolerance = 1e-9) =>
  assert.ok(Math.abs(actual - expected) <= tolerance, `${actual} != ${expected} (tolerance ${tolerance})`);

test("seeded observations are repeatable, use the actual noise SD, and do not consume global randomness", () => {
  const original = Math.random;
  Math.random = () => { throw Error("Global RNG used"); };
  try {
    const a = M.createData(config()), b = M.createData(config());
    assert.deepEqual(a, b);
    assert.notDeepEqual(a.observations, M.createData(config({ seed: 667 })).observations);
    close(a.sigma[0], .01); close(a.sigma.at(-1), .1);
    close(a.sigma[40], Math.sqrt(.001));
    const snapshot = JSON.stringify(a);
    M.compare(a, settings());
    M.compare(a, settings({ weighting: "known", widthMin: .8 }));
    assert.equal(JSON.stringify(a), snapshot, "Inference mutated or resimulated observations");
  } finally { Math.random = original; }
});

test("noise schedules use scale endpoints and each family has the stated generating variance", () => {
  const a = M.createData(config({ noise: "constant" }));
  a.sigma.forEach(s => close(s, .055));
  const b = M.createData(config({ noise: "linear" }));
  close(b.sigma[40], .055);
  const c = M.createData(config({ noiseMin: -1, noiseMax: -1 }));
  c.sigma.forEach(s => close(s, .1));
  const d = M.createData(config({ family: "linear", samples: 3, xmin: -1, xmax: 1 }));
  assert.deepEqual(d.truth, [-1, 0, 1]);
  for (const family of ["poissonian", "gamma"]) {
    const data = M.createData(config({ family }));
    data.x.forEach((v, i) => {
      close(data.truth[i], Math.exp(v));
      close(data.scale[i], 10 ** (-2 + i / (data.x.length - 1)));
      if (family === "poissonian") {
        close(data.exposure[i], 1 / data.scale[i] ** 2);
        close(data.sigma[i] ** 2, data.truth[i] / data.exposure[i]);
      } else {
        close(data.shape[i], 1 / data.scale[i] ** 2);
        close(data.sigma[i] ** 2, data.truth[i] ** 2 / data.shape[i]);
      }
    });
  }
});

test("linear intercept known answers and exact heteroskedastic propagated SD", () => {
  const x = [-1, 0, 1], y = [0, 2, 4], sigma = [1, 2, 4];
  const w = M.weights(sigma, "known");
  const fitted = M.fit(x, y, sigma, 2, "linear", w);
  close(fitted.shift, 2);
  close(fitted.se, 1 / Math.sqrt(1 + .25 + .0625));
  const equal = M.fit(x, y, sigma, 2, "linear", M.weights(sigma, "equal"));
  close(equal.se, Math.sqrt(21) / 3);
});

test("wrong slope creates a weight-dependent noiseless bias, not a rescaling of uncertainty", () => {
  const x = [-1, 0, 1], sigma = [.1, .2, .4];
  const known = M.fit(x, x, sigma, .8, "linear", M.weights(sigma, "known"));
  const equal = M.fit(x, x, sigma, .8, "linear", M.weights(sigma, "equal"));
  close(known.shift, .2 * (-100 + 6.25) / 131.25);
  close(equal.shift, 0);
  assert.ok(known.se < equal.se);
});

test("Gaussian amplitude profiling recovers a known shifted, scaled density", () => {
  const x = M.grid(-4, 4, 121), sigma = x.map(() => .03);
  const y = x.map(t => 1.7 * Astro.normalPdf(t, .35, .8));
  const w = M.weights(sigma, "known"), fitted = M.fit(x, y, sigma, .8, "gaussian", w);
  close(fitted.shift, .35, 2e-7);
  close(fitted.amplitude, 1.7, 2e-7);
  assert.equal(fitted.boundary, false);
  let a = 0, b = 0, c = 0;
  for (let i = 0; i < x.length; i++) {
    const g = Astro.normalPdf(x[i], .35, .8), d = 1.7 * g * (x[i] - .35) / (.8 ** 2);
    a += w[i] * d * d; b += w[i] * d * g; c += w[i] * g * g;
  }
  close(fitted.se, Math.sqrt(c / (a * c - b * b)), 1e-8);
  close(fitted.amplitudeSE, Math.sqrt(a / (a * c - b * b)), 1e-8);
});

test("misspecified Gaussian uncertainty includes residual curvature: finite-difference sensitivity", () => {
  const d = M.createData(config({ samples: 25, repeats: 1 }));
  const w = M.weights(d.sigma, "known"), width = .75;
  const f = M.fit(d.x, d.truth, d.sigma, width, "gaussian", w);
  assert.ok(Math.abs(f.shift) > .01, "Asymmetric weighting should move the wrong-width Gaussian");
  let variance = 0;
  const eps = .0003;
  for (let i = 0; i < d.x.length; i++) {
    const yp = d.truth.slice(), ym = d.truth.slice(); yp[i] += eps; ym[i] -= eps;
    const plus = M.fit(d.x, yp, d.sigma, width, "gaussian", w).shift;
    const minus = M.fit(d.x, ym, d.sigma, width, "gaussian", w).shift;
    variance += (((plus - minus) / (2 * eps)) * d.sigma[i]) ** 2;
  }
  close(f.se, Math.sqrt(variance), .00005);
});

test("Gaussian support boundary and singular fits never receive symmetric confidence intervals", () => {
  const x = M.grid(-1, 1, 51), sigma = x.map(() => .01), w = M.weights(sigma, "known");
  const f = M.fit(x, x.map(t => Astro.normalPdf(t, 2, .7)), sigma, .7, "gaussian", w);
  assert.equal(f.boundary, true);
  assert.equal(f.se, null);
  const flat = M.fit(x, x.map(() => 0), sigma, 1, "gaussian", w);
  assert.equal(flat.se, null);
});

test("linear normal intervals cover the reference, not necessarily the misspecified truth", () => {
  const d = M.createData(config({ family: "linear", samples: 17, repeats: 1600,
    xmin: 0, xmax: 4, noiseMin: -1.5, noiseMax: -1 }));
  const groups = M.compare(d, settings({ widthMin: .5, widthMax: 1, models: 2, weighting: "known" }));
  for (const g of groups) {
    assert.equal(g.summary.intervalCount, 1600);
    assert.ok(g.summary.coverageReference > .925 && g.summary.coverageReference < .975);
    assert.ok(Math.abs(g.summary.sd / g.summary.referenceSE - 1) < .07);
  }
  close(groups[0].summary.coverageTruth, 0);
  assert.ok(groups[1].summary.coverageTruth > .925);
});

test("Poisson fitting maximizes the count likelihood with known exposure, not a Gaussian objective", () => {
  const x = [-Math.LN2, 0, Math.LN2], g = [.5, 1, 2], exposure = [10, 2, 1], counts = [3, 4, 5];
  const y = counts.map((n, i) => n / exposure[i]), sigma = g.map((mu, i) => Math.sqrt(mu / exposure[i]));
  const fitted = M.fit(x, y, sigma, 1, "poissonian", M.weights(sigma, "known"), { exposure });
  close(fitted.amplitude, 12 / 9);
  close(fitted.shift, Math.log(12 / 9));
  close(fitted.amplitudeSE, 1 / 3);
  close(fitted.se, .25);
  const logLikelihood = a => counts.reduce((s, n, i) => s + n * Math.log(a * exposure[i] * g[i]) - a * exposure[i] * g[i], 0);
  const equal = M.fit(x, y, sigma, 1, "poissonian", M.weights(sigma, "equal"), { weighting: "equal" });
  close(equal.amplitude, 12.15 / 5.25);
  assert.ok(logLikelihood(fitted.amplitude) > logLikelihood(equal.amplitude));
  for (const factor of [.8, 1.2]) assert.ok(logLikelihood(fitted.amplitude) > logLikelihood(factor * fitted.amplitude));
  assert.ok(fitted.amplitudeSE < equal.amplitudeSE);
  M.predict(x, fitted, 1, "poissonian").forEach((v, i) => close(v, fitted.amplitude * g[i]));
});

test("Gamma fitting maximizes the shape/rate likelihood and propagates amplitude and log-intercept uncertainty", () => {
  const x = [-Math.LN2, 0, Math.LN2], g = [.5, 1, 2], shape = [3, .5, 2], y = [.3, 2, 5];
  const sigma = g.map((mu, i) => mu / Math.sqrt(shape[i]));
  const fitted = M.fit(x, y, sigma, 1, "gamma", M.weights(sigma, "known"), { shape });
  close(fitted.amplitude, 7.8 / 5.5);
  close(fitted.shift, Math.log(7.8 / 5.5));
  close(fitted.amplitudeSE, 1 / Math.sqrt(5.5));
  close(fitted.se, fitted.amplitudeSE / fitted.amplitude);
  const logLikelihood = a => y.reduce((s, value, i) => s - shape[i] * (Math.log(a * g[i]) + value / (a * g[i])), 0);
  const equal = M.fit(x, y, sigma, 1, "gamma", M.weights(sigma, "equal"), { weighting: "equal" });
  close(equal.amplitude, 12.15 / 5.25);
  assert.ok(logLikelihood(fitted.amplitude) > logLikelihood(equal.amplitude));
  for (const factor of [.8, 1.2]) assert.ok(logLikelihood(fitted.amplitude) > logLikelihood(factor * fitted.amplitude));
  assert.ok(fitted.amplitudeSE < equal.amplitudeSE);
});

test("seeded Poisson draws remain integer counts and reproduce small and large count moments", () => {
  for (const lambda of [.1, 10, 30, 1e6]) {
    const noise = -.5 * Math.log10(lambda);
    const c = config({ family: "poissonian", noise: "constant", samples: 2, repeats: 10000,
      xmin: 0, xmax: Math.LN2, noiseMin: noise, noiseMax: noise });
    const data = M.createData(c), values = data.observations.map(y => y[0] * data.exposure[0]);
    assert.deepEqual(data.observations, M.createData(c).observations);
    values.forEach(n => { assert.ok(n >= 0); close(n, Math.round(n), 1e-7); });
    const n = values.length, avg = values.reduce((s, v) => s + v, 0) / n;
    const variance = values.reduce((s, v) => s + (v - avg) ** 2, 0) / (n - 1);
    close(avg, lambda, 5 * Math.sqrt(lambda / n));
    close(variance / lambda, 1, 5 * Math.sqrt((2 + 1 / lambda) / n));
  }
});

test("seeded Gamma observations are positive with the requested mean and variance, including shape below one", () => {
  for (const shape of [.1, 2, 10000]) {
    const noise = -.5 * Math.log10(shape);
    const c = config({ family: "gamma", noise: "constant", samples: 2, repeats: 10000,
      xmin: 0, xmax: Math.LN2, noiseMin: noise, noiseMax: noise });
    const data = M.createData(c), values = data.observations.map(y => y[0]);
    assert.deepEqual(data.observations, M.createData(c).observations);
    assert.ok(values.every(v => Number.isFinite(v) && v > 0));
    const n = values.length, avg = values.reduce((s, v) => s + v, 0) / n;
    const variance = values.reduce((s, v) => s + (v - avg) ** 2, 0) / (n - 1);
    close(avg, 1, 5 / Math.sqrt(shape * n));
    close(variance * shape, 1, 5 * Math.sqrt((2 + 6 / shape) / n));
  }
});

test("positive-response amplitude variances match repeated experiments even with a wrong fixed slope", () => {
  for (const family of ["poissonian", "gamma"]) {
    const data = M.createData(config({ family, samples: 11, repeats: 3000, xmin: -1, xmax: 1, noiseMin: -.4, noiseMax: .1 }));
    const before = JSON.stringify(data);
    for (const weighting of ["known", "equal"]) {
      const groups = M.compare(data, settings({ weighting, widthMin: .7, widthMax: 1.3 }));
      close(groups[1].reference.shift, 0);
      for (const group of groups) {
        const values = group.fits.map(f => f.amplitude), n = values.length;
        const avg = values.reduce((s, v) => s + v, 0) / n;
        const sd = Math.sqrt(values.reduce((s, v) => s + (v - avg) ** 2, 0) / (n - 1));
        close(avg, group.reference.amplitude, 5 * group.reference.amplitudeSE / Math.sqrt(n));
        close(sd / group.reference.amplitudeSE, 1, .1);
      }
    }
    assert.equal(JSON.stringify(data), before, "Changing objective must not change counts or responses");
  }
});

test("zero total counts produce an unbounded log-intercept, never a fabricated zero shift or uncertainty", () => {
  const data = M.createData(config({ family: "poissonian", samples: 2, repeats: 8, xmin: -10, xmax: -9, noiseMin: 1, noiseMax: 1 }));
  assert.ok(data.observations.every(y => y.every(v => v === 0)));
  for (const weighting of ["known", "equal"]) {
    const groups = M.compare(data, settings({ weighting }));
    for (const g of groups) {
      assert.ok(g.fits.every(f => f.shift === null && f.se === null && f.amplitude === 0 && f.boundary));
      assert.deepEqual(M.predict(data.x, g.fits[0], g.width, "poissonian"), [0, 0]);
      assert.equal(g.summary.finiteCount, 0);
      assert.equal(g.summary.mean, null);
      assert.equal(g.summary.sd, null);
      assert.equal(g.summary.mcse, null);
      assert.equal(g.summary.intervalCount, 0);
      assert.equal(g.summary.coverageTruth, null);
      assert.equal(g.summary.boundaryCount, 8);
      assert.ok(Number.isFinite(g.reference.shift) && g.reference.se > 0);
    }
    assert.throws(() => M.biasTrend(groups), /finite paired/);
  }
  const summary = M.summarize([{ shift: null, se: null, boundary: true }, { shift: 0, se: .1 }, { shift: .2, se: .1 }], { shift: 0, se: .1 });
  close(summary.mean, .1);
  close(summary.mcse, .1);
  assert.equal(summary.finiteCount, 2);
  assert.equal(summary.intervalCount, 2);
  close(summary.coverageTruth, .5);
});

test("paired trend uncertainty uses independent realisations, not model count", () => {
  const groups = [1, 2, 3].map(width => ({ width, fits: [0, 1, 2, 3].map(z => ({ shift: 2 * width + z })) }));
  const trend = M.biasTrend(groups);
  close(trend[0].mean, 3.5);
  close(trend.at(-1).mean, 7.5);
  close(trend[0].sd, Math.sqrt(5 / 3));
  close(trend[0].meanSE, Math.sqrt(5 / 3) / 2);
  assert.throws(() => M.biasTrend(groups.map(g => ({ ...g, width: 1 }))), Astro.ValidationError);
  const incomplete = groups.map(g => ({ ...g, fits: [...g.fits, { shift: null }] }));
  assert.deepEqual(M.biasTrend(incomplete), trend, "An unbounded estimate is not a zero-shift paired realisation");
});

test("one realisation and repeated model widths have honest unavailable empirical summaries", () => {
  const d = M.createData(config({ family: "linear", repeats: 1 }));
  const groups = M.compare(d, settings({ widthMin: 1, widthMax: 1 }));
  assert.equal(groups[0].summary.sd, null);
  assert.equal(groups[0].summary.mcse, null);
  assert.deepEqual(groups[0].fits, groups[2].fits);
  const h = M.histogram(groups[0].fits.map(f => f.shift));
  close(h.points.reduce((s, p) => s + p[1] * h.step, 0), 1);
});

test("unsupported, reversed, nonfinite, underidentified and oversized inputs fail explicitly", () => {
  for (const change of [
    { family: "unsupported" }, { noise: "oops" }, { seed: -1 },
    { seed: 1.2 }, { samples: 1 }, { samples: 2 }, { repeats: 0 }, { xmin: 4, xmax: -4 },
    { noiseMin: -1, noiseMax: -2 }, { noiseMax: NaN }, { xmin: -11 }, { samples: 10000, repeats: 10000 }
  ]) assert.throws(() => M.createData(config(change)), Astro.ValidationError);
  const d = M.createData(config());
  for (const change of [{ models: 1 }, { widthMin: 2 }, { widthMin: 1.2, widthMax: 1 }, { weighting: "wrong" }])
    assert.throws(() => M.compare(d, settings(change)), Astro.ValidationError);
  const large = M.createData(config({ samples: 1000, repeats: 400 }));
  assert.throws(() => M.compare(large, settings()), /budget/);
  assert.throws(() => M.fit([0, 1], [1], [1, 1], 1, "linear", [1, 1]), Astro.ValidationError);
  assert.throws(() => M.fit([0, 1], [1, 2], [1, 0], 1, "linear", [1, 1]), Astro.ValidationError);
  assert.throws(() => M.createData(config({ family: "gamma", noiseMax: 1 })), /Gamma relative noise/);
  assert.throws(() => M.createData(config({ family: "poissonian", xmin: 9, xmax: 10, noiseMin: -3 })), /Poisson means/);
  for (const family of ["poissonian", "gamma"]) {
    assert.throws(() => M.fit([0, 1], [-1, 2], [1, 1], 1, family, [1, 1], { weighting: "equal" }), Astro.ValidationError);
    assert.throws(() => M.fit([0, 1], [1, 2], [1, 1], 1, family, [1, 1]), /required/);
  }
});
