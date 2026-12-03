#ifndef EAMXX_LP05_ICENUC_PROCESS_INTERFACE_HPP
#define EAMXX_LP05_ICENUC_PROCESS_INTERFACE_HPP

#include "share/atm_process/atmosphere_process.hpp"

#include <mam4xx/nucleate_ice.hpp>

#include <ekat_parameter_list.hpp>

#include <string>
#include <vector>

namespace scream
{

class DataInterpolation;

/*
 * Liu & Penner (2005) cirrus ice nucleation driven by prescribed aerosol.
 *
 * This process calls the mam4xx port of LP05 (mam4::NucleateIce::nucleati)
 * without running the rest of MAM4xx. Sulfate and dust number concentrations
 * are read from file (e.g. written by a nudged MAM4xx run) with time and
 * space interpolation, so that seeded and control simulations see identical
 * background aerosol. Its main output is ni_activated, which P3 uses for
 * cirrus temperatures when use_aerosol_cirrus_ice_nucleation is on.
 *
 * Optional cirrus seeding adds a fixed number of seed ice nucleating
 * particles to the dust (heterogeneous INP) number inside a lat/lon/pressure
 * box.
 */
class LP05IceNuc : public AtmosphereProcess
{
public:
  using KT            = ekat::KokkosTypes<DefaultDevice>;
  using view_1d       = typename KT::template view_1d<Real>;
  using view_2d       = typename KT::template view_2d<Real>;
  using const_view_1d = typename KT::template view_1d<const Real>;
  using const_view_2d = typename KT::template view_2d<const Real>;

  LP05IceNuc (const ekat::Comm& comm, const ekat::ParameterList& params);

  AtmosphereProcessType type () const { return AtmosphereProcessType::Physics; }

  std::string name () const { return "lp05_icenuc"; }

  void create_requests ();

protected:

  void initialize_impl (const RunType run_type);
  void run_impl        (const double dt);
  void finalize_impl   () { /* Nothing to do */ }

  std::shared_ptr<const AbstractGrid> m_grid;
  int m_num_cols;
  int m_num_levs;

  std::shared_ptr<DataInterpolation> m_data_interpolation;
  std::shared_ptr<DataInterpolation> m_seed_interpolation;

  mam4::NucleateIce m_nucleate_ice;

  // LP05 settings
  Real m_subgrid;       // subgrid-scale factor on RH (EAM: 1.2 for P3+SHOC)
  Real m_wsubice_min;   // floor on nucleation updraft [m/s]
  Real m_wsubice_max;   // cap on nucleation updraft [m/s]
  Real m_dust_scale;    // multiplier on prescribed dust number
  int  m_top_lev;       // levels above this use wsubice=0.001 (as mam4_aci)

  // Nucleation updraft (see constructor)
  int  m_updraft_method;   // 0: tke, 1: eam_gaussian, 2: pdf_integral
  Real m_sigma_w_extra;    // extra subgrid w std dev added to SHOC's [m/s]
  int  m_pdf_num_bins;     // pdf_integral: number of updraft bins
  Real m_pdf_num_sigma;    // pdf_integral: bins span w0 +/- this many sigma
  int  m_sigma_w_extra_method;  // 0: constant (sigma_w_extra), 1: scale_aware
  Real m_sw_dx_ratio;            // scale_aware: effective resolution / grid spacing
  std::vector<Real> m_sw_table_L;      // scale_aware: box size L [km]
  std::vector<Real> m_sw_table_sigma;  // scale_aware: sigma_sub(L) [m/s]
  view_1d m_sigma_extra_col;     // sigma_w_extra per column [m/s]
  bool m_het_fallback;     // dust freezing where LP05's hom branch gives no ice
  bool m_preexisting_ice;  // EAM use_preexisting_ice (Shi et al. 2015)
  Real m_fhom_override;    // >= 0: replaces fhom (test switch); < 0: computed

  // Nucleation scheme in the cirrus regime (see constructor)
  int  m_scheme;           // 0: lp05, 1: k22 (Kärcher 2022) below m_k22_t_max
  Real m_k22_t_max;        // [K], K22 only below this (LP05 above)
  Real m_k22_rhi_min;      // K22 only where ice saturation ratio >= this
  Real m_k22_dust_s_minus, m_k22_dust_s_plus;  // dust ramp spectrum
  Real m_k22_seed_s_minus, m_k22_seed_s_plus;  // seed ramp spectrum
  Real m_k22_alpha_inp;    // deposition coefficient, INP-derived ice
  Real m_k22_alpha_ci;     // deposition coefficient, pre-existing ice
  Real m_k22_alpha_hom;    // deposition coefficient, homogeneous freezing
  Real m_k22_r_drop;       // [m] solution droplet radius (homogeneous freezing)
  Real m_k22_r_inp;        // [m] INP core radius

  // Work arrays for the nucleation updraft
  view_2d m_dz;         // layer thickness [m]
  view_2d m_w_sec_int;  // w variance at interfaces [m2/s2]

  // Seeding settings
  Real m_seed_num_per_liter;  // seed INP number concentration [#/L]
  Real m_seed_lat_min, m_seed_lat_max;  // [deg]
  Real m_seed_lon_min, m_seed_lon_max;  // [deg], 0-360
  Real m_seed_p_min,   m_seed_p_max;    // [Pa]
  Real m_seed_t_max;                    // [K], seeds only below this
  bool m_seed_from_file;                // seed INP field from seed_inp_files
  std::string m_seed_file_var;          // its variable name [#/kg]

  std::string m_aero_source;  // "file" or "mam4_aci"
  std::string m_ni_name;      // output field name (default ni_activated)

  // Names of the prescribed fields in the input file(s)
  std::string m_so4_file_name;
  std::string m_dst_file_name;
};

} // namespace scream

#endif // EAMXX_LP05_ICENUC_PROCESS_INTERFACE_HPP
