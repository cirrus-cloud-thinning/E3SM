#ifndef EAMXX_K22_NUCLEATION_HPP
#define EAMXX_K22_NUCLEATION_HPP

// K22 cirrus ice nucleation for one constant updraft, written from:
//   Kärcher (2022), JGR 127, e2022JD036907 ("K22"; Eqs. 3-24, Appendix A)
//   Kärcher, DeMott, Jensen & Harrington (2022), JGR 127, e2021JD035805
//     ("KDJH22"; Eq. 16, homogeneous freezing-relaxation threshold s_hom)
//   Ren & MacKenzie (2005), QJRMS 131, 1585 ("RM05"; Eqs. 25, A.9, n_hom)
//   Koop et al. (2000), Nature 406, 611 (homogeneous freezing rate)
//   Murphy & Koop (2005), QJRMS 131, 1539 (vapour pressures, latent heat)
// analysis/k22.py in the cirrus-cloud-thinning project repo is the Python
// version these functions are checked against.
//
// Algorithm (K22 Figure 3): s_hom from (T, w); quenching velocity w_down at
// s_hom from all INP types and pre-existing ice. If w_down < w (freezing
// regime) new ice = sum_j n_j Phi_j(s_hom) + n_hom(w - w_down); otherwise
// (quenching regime) find s_hat < s_hom with w_down(s_hat) = w and new ice =
// sum_j n_j Phi_j(s_hat). INP spectra are linear ramps (K22 Eq. 13) with the
// closed-form activation-growth integral (K22 Eqs. 21-23).
//
// Units: SI (T [K], p [Pa], w [m/s], numbers [1/m3], radii [m]); s is the
// ice supersaturation S_i - 1.

#include "share/core/eamxx_types.hpp"

#include <Kokkos_Core.hpp>

namespace scream {
namespace k22 {

// Physical constants
constexpr Real k_b     = 1.380649e-23;
constexpr Real n_avo   = 6.02214076e23;
constexpr Real m_w     = 0.018015;     // kg/mol
constexpr Real m_air   = 0.028966;
constexpr Real r_v     = k_b*n_avo/m_w;
constexpr Real r_d     = k_b*n_avo/m_air;
constexpr Real cp_air  = 1004.67;
constexpr Real grav    = 9.80665;
constexpr Real gamma_d = grav/cp_air;  // K/m
constexpr Real rho_ice = 917.0;
constexpr Real nu_h2o  = m_w/(rho_ice*n_avo);  // m3, H2O molecule volume in ice
constexpr Real pi      = 3.14159265358979323846;

// One INP type: number [1/m3], linear-ramp spectrum, deposition coefficient
struct Inp {
  Real n = 0, s_minus = 0.3, s_plus = 0.4, alpha = 0.3;
};

struct Params {
  Real r_inp     = 0.2e-6;   // INP core radius (K22 2.5.1)
  Real r_drop    = 0.25e-6;  // solution droplet radius for hom. freezing
  Real alpha_hom = 0.7;      // KDJH22 3.2
  Real alpha_ci  = 0.1;      // pre-existing ice (K22 Appendix A)
};

struct Env {
  Real T, a, nsat, dv, vth;
};

KOKKOS_INLINE_FUNCTION Real esat_ice (const Real T) {     // Pa, MK05 Eq. 7
  return Kokkos::exp(9.550426 - 5723.265/T + 3.53068*Kokkos::log(T) - 0.00728332*T);
}

KOKKOS_INLINE_FUNCTION Real esat_liq (const Real T) {     // Pa, MK05 Eq. 10
  const Real lnT = Kokkos::log(T);
  return Kokkos::exp(54.842763 - 6763.22/T - 4.210*lnT + 0.000367*T
                     + Kokkos::tanh(0.0415*(T - 218.8))
                       *(53.878 - 1331.22/T - 9.44523*lnT + 0.014025*T));
}

KOKKOS_INLINE_FUNCTION Env make_env (const Real T, const Real p) {
  Env e;
  e.T = T;
  const Real lsub = (46782.5 + 35.8925*T - 0.07414*T*T
                     + 541.5*Kokkos::exp(-(T/123.75)*(T/123.75)))/m_w;     // MK05 Eq. 5
  e.a    = gamma_d/T*(lsub/(r_v*T) - cp_air/r_d);                          // K22 Eq. 3
  e.nsat = esat_ice(T)/(k_b*T);
  e.dv   = 0.211e-4*Kokkos::pow(T/273.15, Real(1.94))*(101325.0/p);        // P&K 13-3
  e.vth  = Kokkos::sqrt(8*k_b*T/(pi*m_w/n_avo));
  return e;
}

// K22 Eq. 4 growth coefficients
KOKKOS_INLINE_FUNCTION void b1b2 (const Env& e, const Real alpha, Real& b1, Real& b2) {
  b1 = nu_h2o*e.nsat*alpha*e.vth/4;
  b2 = alpha*e.vth/(4*e.dv);
}

KOKKOS_INLINE_FUNCTION Real ramp_phi (const Inp& j, const Real s) {
  const Real x = (s - j.s_minus)/(j.s_plus - j.s_minus);
  return x <= 0 ? Real(0) : (x >= 1 ? Real(1) : x);
}

// Activation-growth integral of a linear ramp, K22 Eqs. 21-23
KOKKOS_INLINE_FUNCTION Real act_growth_ramp (const Inp& j, const Real s,
                                             const Real kappa, const Real delta) {
  if (s <= j.s_minus) return 0;
  const Real ks2 = kappa*s*s;
  const Real c   = Kokkos::sqrt(ks2/(1 + ks2));
  const Real fac = 1/(s*Kokkos::sqrt(kappa));
  const Real zm  = j.s_minus/s;
  const Real zp  = Kokkos::fmin(j.s_plus/s, Real(1));
  const Real df  = fac*(Kokkos::asin(zp*c) - Kokkos::asin(zm*c));
  const Real dg  = zp*Kokkos::sqrt(1 + ks2*(1 - zp*zp)) - zm*Kokkos::sqrt(1 + ks2*(1 - zm*zm));
  return (Real(0.5)*(1 + delta)*s*((1 + ks2)*df + dg) + s*df/(1 + delta))
         /(j.s_plus - j.s_minus) - 2*ramp_phi(j, s);
}

// Growth regime parameter kappa (K22 Eq. 18 with Eqs. 7, 8) and delta = b2 r0
KOKKOS_INLINE_FUNCTION void kappa_delta (const Env& e, const Real w, const Real alpha,
                                         const Real r0, Real& b1, Real& b2,
                                         Real& kappa, Real& delta) {
  b1b2(e, alpha, b1, b2);
  delta = b2*r0;
  kappa = b1*b2/(e.a*w*(1 + delta)*(1 + delta));
}

// Quenching velocity [m/s] at supersaturation s (K22 Eqs. 5, 19, 24, A2-A3)
template <int NINP>
KOKKOS_INLINE_FUNCTION Real w_down (const Env& e, const Real s, const Real w,
                                    const Inp (&inp)[NINP], const Real nci,
                                    const Real rci, const Params& prm) {
  Real tot = 0, b1, b2, kappa, delta;
  for (int j=0; j<NINP; ++j) {
    if (inp[j].n <= 0) continue;
    kappa_delta(e, w, inp[j].alpha, prm.r_inp, b1, b2, kappa, delta);
    tot += b1/(b2*b2)*inp[j].n*act_growth_ramp(inp[j], s, kappa, delta);
  }
  if (nci > 0 && rci > 0) {
    kappa_delta(e, w, prm.alpha_ci, rci, b1, b2, kappa, delta);
    const Real r = (1 + delta)*Kokkos::sqrt(1 + kappa*s*s) - 1;
    tot += b1/(b2*b2)*nci*r*r/(1 + r);
  }
  return 4*pi*s/(nu_h2o*e.nsat)*tot/(e.a*(s + 1));
}

KOKKOS_INLINE_FUNCTION Real zeta (const Real T) {       // RM05 Eq. 21, |d ln J/dT|
  return Real(304.4) - T*(2 - Real(0.004)*T);
}

KOKKOS_INLINE_FUNCTION Real koop_log10J (const Real d) {  // Koop et al. 2000
  return -906.7 + 8502.0*d - 26924.0*d*d + 29180.0*d*d*d;
}

// s_hom for monodisperse droplets (KDJH22 Eq. 16): V J(Delta a_w) = zeta Gamma w,
// with Delta a_w = s e_i/e_w for droplets in equilibrium.
KOKKOS_INLINE_FUNCTION Real s_hom (const Real T, const Real w, const Real r_drop) {
  const Real rcm = r_drop*100;
  const Real V = 4*pi/3*rcm*rcm*rcm;                         // cm3
  const Real target = Kokkos::log10(zeta(T)*gamma_d*w/V);    // log10 J [cm-3 s-1]
  Real lo = 0.2, hi = 0.45;
  for (int it=0; it<60; ++it) {
    const Real mid = Real(0.5)*(lo + hi);
    if (koop_log10J(mid) < target) lo = mid; else hi = mid;
  }
  return Real(0.5)*(lo + hi)*esat_liq(T)/esat_ice(T);
}

// Homogeneously nucleated ice [1/m3] at updraft w (RM05 Eqs. 25, A.9),
// capped at the droplet number n_aer
KOKKOS_INLINE_FUNCTION Real n_hom (const Env& e, const Real w, const Real shom,
                                   const Real n_aer, const Params& prm) {
  if (w <= 0) return 0;
  Real b1, b2;
  b1b2(e, prm.alpha_hom, b1, b2);
  b1 *= shom;                                  // RM05 b1 = b (S - 1)
  const Real delta = b2*prm.r_drop;
  const Real tau   = 1/(zeta(e.T)*gamma_d*w);
  const Real kappa = 2*b1*b2*tau/((1 + delta)*(1 + delta));
  const Real q = 3/(2 + Kokkos::sqrt(1 + 9*kappa/pi));
  const Real X = Real(0.5)*(1 + delta)*kappa*q + q/(1 + delta) + delta - 1;
  const Real n = (shom + 1)/shom*e.a*w*b2/(4*pi*e.dv*X);
  return Kokkos::fmin(n, n_aer);
}

// New ice [1/m3] from one formation event in a constant updraft w.
// inp: INP types; nci, rci: in-cloud pre-existing ice number [1/m3] and mean
// volume radius [m] (0 for none); n_aer: solution droplet number [1/m3].
// Outputs: n_het, n_hom [1/m3], s_max (s_hom or s_hat) and w_dn (w_down at s_hom).
template <int NINP>
KOKKOS_INLINE_FUNCTION Real nucleate (const Real T, const Real p, const Real w,
                                      const Inp (&inp)[NINP], const Real nci,
                                      const Real rci, const Real n_aer,
                                      const Params& prm,
                                      Real& n_het, Real& n_hm, Real& s_max, Real& w_dn) {
  n_het = 0; n_hm = 0; s_max = 0; w_dn = 0;
  if (w <= 0) return 0;
  const Env e = make_env(T, p);
  const Real sh = s_hom(T, w, prm.r_drop);
  w_dn = w_down(e, sh, w, inp, nci, rci, prm);
  if (w_dn < w) {                                   // freezing regime (or no INP)
    for (int j=0; j<NINP; ++j) n_het += inp[j].n*ramp_phi(inp[j], sh);
    n_hm  = n_hom(e, w - w_dn, sh, n_aer, prm);
    s_max = sh;
  } else {                                          // quenching regime
    Real lo = 0, hi = sh;
    for (int it=0; it<50; ++it) {
      const Real mid = Real(0.5)*(lo + hi);
      if (w_down(e, mid, w, inp, nci, rci, prm) < w) lo = mid; else hi = mid;
    }
    s_max = Real(0.5)*(lo + hi);
    for (int j=0; j<NINP; ++j) n_het += inp[j].n*ramp_phi(inp[j], s_max);
  }
  return n_het + n_hm;
}

} // namespace k22
} // namespace scream

#endif // EAMXX_K22_NUCLEATION_HPP
