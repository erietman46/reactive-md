// ===== Single-bond patchy LJ, C2 double well (B = 1, k_h = 0): shared numerics. sigma_0 = eps_0 = k_BT = m = 1 =====
var PL = {};
(function (M) {
  var TW = Math.pow(2, 1 / 6), RC = 2.5, RB = 0.6, RH = 0.85, TIN = 24, TOUT = 30;
  var USH = 4 * (Math.pow(RC, -12) - Math.pow(RC, -6)), U0M = -1 - USH;
  M.TW = TW; M.RB = RB; M.RH = RH; M.RC = RC; M.SIGB = RB / TW; M.U0M = U0M; M.REF = 7;
  function S(x) { return x <= 0 ? 0 : x >= 1 ? 1 : x * x * x * (10 + x * (-15 + 6 * x)); }
  function U0(r) { if (r >= RC) return 0; var q = Math.pow(r, -6); return 4 * (q * q - q) - USH; }
  function alphas(eb, uh) {
    return [72 * eb * (RH - RB) * (RH - RB) / (RB * RB * (uh + eb)), 72 * (TW - RH) * (TW - RH) / (TW * TW * (uh - U0M))];
  }
  function Ub(r, eb, uh) {
    if (r >= TW) return U0(r);
    var a = alphas(eb, uh), t, o, q;
    if (r <= RB) { q = Math.pow(RB / TW / r, 6); return 4 * eb * (q * q - q); }
    if (r <= RH) { t = (r - RB) / (RH - RB); o = 1 - t; return -eb + (uh + eb) * (S(t) + 0.5 * a[0] * t * t * o * o * o); }
    t = (TW - r) / (TW - RH); o = 1 - t; return U0M + (uh - U0M) * (S(t) + 0.5 * a[1] * t * t * o * o * o);
  }
  M.S = S; M.U0 = U0; M.Ub = Ub; M.alphas = alphas;
  // U = (1 - G) U0(r) + G Ub(r), G = g_i g_j, evaluated in this form throughout (never as U0 + G (Ub - U0)).
  // 1 - G = q_i + g_i q_j with q = 1 - g = S(1 - t), so no nearly equal numbers are subtracted.
  // Orientational average: the two patch cosines are independent and uniform on [-1,1]. Exact weights for
  // g = 0 and g = 1, Gauss-Legendre in the switching band, log-sum-exp.
  function gauleg(n) {
    var x = [], w = [], i, j, z, p1, p2, p3, pp, dz;
    for (i = 0; i < n; i++) {
      z = Math.cos(Math.PI * (i + 0.75) / (n + 0.5));
      do { p1 = 1; p2 = 0; for (j = 0; j < n; j++) { p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); }
        pp = n * (z * p1 - p2) / (z * z - 1); dz = p1 / pp; z -= dz; } while (Math.abs(dz) > 1e-15);
      x.push(0.5 - 0.5 * z); w.push(1 / ((1 - z * z) * pp * pp));
    }
    return [x, w];
  }
  var ci = Math.cos(TIN * Math.PI / 180), co = Math.cos(TOUT * Math.PI / 180), GL = gauleg(36);
  var gg = [1], qq = [0], pp = [(1 - ci) / 2], i, j; for (i = 0; i < 36; i++) { gg.push(S(GL[0][i])); qq.push(S(1 - GL[0][i])); pp.push(GL[1][i] * (ci - co) / 2); }
  var GP = [], QP = [], PP = [], p0 = 0, pin = pp.reduce(function (a, b) { return a + b; }, 0); p0 = 1 - pin * pin;
  for (i = 0; i < gg.length; i++) for (j = i; j < gg.length; j++) { GP.push(gg[i] * gg[j]); QP.push(qq[i] + gg[i] * qq[j]); PP.push(pp[i] * pp[j] * (i === j ? 1 : 2)); }
  GP = Float64Array.from(GP); QP = Float64Array.from(QP); PP = Float64Array.from(PP);
  function w(r, eb, uh) {
    var u0 = U0(r); if (r >= TW) return u0;
    var ub = Ub(r, eb, uh), m = Math.min(u0, ub), s = p0 * Math.exp(m - u0), n = GP.length, k;
    for (k = 0; k < n; k++) s += PP[k] * Math.exp(m - (QP[k] * u0 + GP[k] * ub));
    return m - Math.log(s);
  }
  // Boltzmann averages over the patch directions at distance r: <G>, <1-G>, <(1-G) U0>, <G Ub>
  function avg(r, eb, uh) {
    var u0 = U0(r), ub = Ub(r, eb, uh), m = r < TW ? Math.min(u0, ub) : u0, z = p0 * Math.exp(m - u0), g = 0, q = z, n = GP.length, k, b;
    for (k = 0; k < n; k++) { b = PP[k] * Math.exp(m - (r < TW ? QP[k] * u0 + GP[k] * ub : u0)); z += b; g += b * GP[k]; q += b * QP[k]; }
    return { G: g / z, Q: q / z, eU0: q / z * u0, eUb: g / z * ub };
  }
  M.w = w; M.avg = avg;
  function curve(eb, uh, dr, r0, r1) { var R = [], W = [], n = Math.round((r1 - r0) / dr); for (var i = 0; i <= n; i++) { R.push(r0 + i * dr); W.push(w(R[i], eb, uh)); } return { R: R, W: W }; }
  M.curve = curve;
  function golden(f, a, b) { var g = 0.6180339887498949, c = b - g * (b - a), d = a + g * (b - a), fc = f(c), fd = f(d); for (var i = 0; i < 34; i++) { if (fc < fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c); } else { a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d); } } return 0.5 * (a + b); }
  // D, barrier, K = rho_D/rho_M^2 = 2 pi int_0^{r_top} r^2 exp(-w) dr (composite Gauss-Legendre)
  var G8 = gauleg(12), ED = [0.5, 0.54, 0.57, 0.6, 0.63, 0.66, 0.7, 0.76];
  function obs(eb, uh) {
    var f = function (r) { return w(r, eb, uh); }, rb = golden(f, 0.58, 0.64), rt = golden(function (r) { return -f(r); }, 0.76, 0.9), K = 0, k, i, a, b, r;
    var e = ED.concat([rt]);
    for (k = 0; k < e.length - 1; k++) { a = e[k]; b = e[k + 1]; for (i = 0; i < 12; i++) { r = a + (b - a) * G8[0][i]; K += (b - a) * G8[1][i] * r * r * Math.exp(-f(r)); } }
    K *= 2 * Math.PI; var al = alphas(eb, uh), wt = f(rt);
    return { eb: eb, uh: uh, D: -f(rb), r1: rb, rt: rt, wt: wt, dW: wt - U0M, K: K, a1: al[0], a2: al[1], kf: 2 * Math.PI * rt * rt * Math.exp(-wt) / Math.sqrt(Math.PI) };
  }
  M.obs = obs;
  // Newton for (eps_b, u_h): barrier dW plus either D (key 'D') or K (key 'K')
  function solve(key, val, dW, x0) {
    var x = x0 ? x0.slice() : [(key === 'D' ? val : 2 + Math.log(val / 1.056)) + 6.2444, dW - 7.09], it;
    var res = function (x) { var o = obs(x[0], x[1]); return [key === 'D' ? o.D - val : Math.log(o.K / val), o.dW - dW, o]; };
    for (it = 0; it < 12; it++) {
      var F = res(x); if (Math.abs(F[0]) < 1e-9 && Math.abs(F[1]) < 1e-9) break;
      var h = 1e-4, A = res([x[0] + h, x[1]]), B = res([x[0], x[1] + h]);
      var a = (A[0] - F[0]) / h, c = (A[1] - F[1]) / h, b = (B[0] - F[0]) / h, d = (B[1] - F[1]) / h, det = a * d - b * c;
      x = [x[0] - (d * F[0] - b * F[1]) / det, Math.max(U0M + 0.08, x[1] - (a * F[1] - c * F[0]) / det)];
    }
    var o = F[2]; o.ok = Math.abs(F[0]) < 1e-6 && Math.abs(F[1]) < 1e-6 && o.a1 < 20 && o.a2 < 20; return o;
  }
  M.solve = solve;
  M.KofD = function (D) { return solve('D', D, M.REF).K; };   // K fixed for this D: its value at the reference barrier 7
  M.model = function (D, dW, hold, K) { return hold === 'D' ? solve('D', D, dW) : solve('K', K || M.KofD(D), dW); };
  // ideal chemical equilibrium 2 M <=> D at total density rho
  M.mix = function (K, rho) { var m = rho === 0 ? 0 : (Math.sqrt(1 + 8 * K * rho) - 1) / (4 * K); return { rm: m, rd: (rho - m) / 2, X: 1 - m / rho }; };
  // Bond lifetime and relaxation time. kf = transition-state flux over the PMF barrier times the MD-measured transmission factor.
  M.kappa = 1;
  M.kin = function (K, kf, rho) { var k1 = M.kappa * kf, kd = k1 / K, m = M.mix(K, rho); return { tb: 1 / kd, tr: 1 / (kd + 4 * k1 * m.rm) }; };
  // Largest K that keeps X <= Xmax and t_run >= nrel relaxation times
  M.Kmax = function (kf, rho, trun, Xmax, nrel) {
    var kc = Xmax / (2 * (1 - Xmax) * (1 - Xmax)) / rho, lo = -6, hi = 14; 
    for (var i = 0; i < 60; i++) { var c = 0.5 * (lo + hi), t = M.kin(Math.exp(c), kf, rho).tr; if (trun / t >= nrel) lo = c; else hi = c; }
    return { comp: kc, kin: Math.exp(lo), K: Math.min(kc, Math.exp(lo)) };
  };
})(PL);
if (typeof module !== "undefined") module.exports = PL;

