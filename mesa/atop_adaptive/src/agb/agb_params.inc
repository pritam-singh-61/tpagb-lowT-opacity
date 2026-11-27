!------- for use during AGB evolution ---------------------

! fixed quantities

! integer :: evol_phase
  ! x_integer_ctrl(2) = evol phase

  ! x_logical_ctrl(2) = save hdf5 files

! variable quantities- ENSURE THERE IS NO CONFLICT WITH OTHER USAGE OF THESE PARAMETERS

! xtra quantities
integer, parameter :: x_max_LHe = 1
integer, parameter :: x_he_core_mass = 2
integer, parameter :: x_interpulse_core_mass_growth = 3
integer, parameter :: x_min_core_mass_after_TDU = 4
integer, parameter :: x_max_core_mass_before_TDU = 5
! Resolution controls that the run changes step by step. MESA does not save controls in photos and re-reads the
! inlist when it restarts, so without this a restart would put them back to their inlist values (e.g.
! varcontrol_target 1d-3 instead of ~2d-5). xtra/lxtra are saved in photos: the values are kept there every step
! and put back in extras_startup on a restart.
integer, parameter :: x_varcontrol_target = 6        ! s% varcontrol_target       (resolve_TDU)
integer, parameter :: x_mesh_dlogX_dlogP_extra = 7   ! s% mesh_dlogX_dlogP_extra(1) (resolve_TDU)
integer, parameter :: x_conv_env_bot = 8             ! conv_env_bot (module variable used by resolve_TDU)
! ixtra quantities
integer, parameter :: ix_TP_count = 1
! lxtra quantities
! integer, parameter :: lx_keep_hydro_off = 1
! integer, parameter :: lx_hydro_on = 2
integer, parameter :: lx_in_LHe_peak = 3
integer, parameter :: lx_env_overshoot_off = 4       ! check_for_HTDU had switched envelope overshooting off
integer, parameter :: lx_max_years_10 = 5            ! extras_start_step had set max_years_for_timestep = 10


character(len=20) :: envelope_overshooting_scheme
real(dp) :: VCT
real(dp) :: MXP
! real(dp) :: overshoot_1_f
! real(dp) :: overshoot_1_f0
! real(dp) :: overshoot_2_f
! real(dp) :: overshoot_2_f0
! real(dp) :: surface_alpha_mlt
! real(dp) :: alpha_e = 2.5
real(dp) :: logP
real(dp) :: conv_env_bot
integer :: num_extra_history_columns_eagb = 16
integer :: num_extra_history_columns_tpagb = 29
integer :: num_extra_profile_columns_tpagb = 3
integer :: num_extra_history_columns_post_agb = 3
real(dp), dimension(200) :: frac_HI_old

! ----------------------------------------------------------------


! ============================================================
! Adaptive ATOP opacity tracking
! ============================================================

logical, save :: atop_initialized = .false.
logical, save :: atop_waiting_for_stable = .false.
logical, save :: atop_carbon_star = .false.

integer, parameter :: atop_history_size = 8
integer, parameter :: atop_stable_required = 6

integer, save :: atop_history_count = 0
integer, save :: atop_stable_count = 0

real(dp), save :: atop_last_compiled_co = -1d0
real(dp), save :: atop_candidate_co = -1d0

real(dp), save :: atop_co_history(atop_history_size) = -1d0
real(dp), save :: atop_c_history(atop_history_size) = -1d0
real(dp), save :: atop_o_history(atop_history_size) = -1d0

! Trigger threshold:
! 0.025 dex ~ 6 percent change in number C/O.
real(dp), parameter :: atop_trigger_dex = 0.025d0

! Stability tolerance:
! composition must vary by less than this over the
! rolling history.
real(dp), parameter :: atop_stability_dex = 0.003d0

! Physical carbon-star threshold.
real(dp), parameter :: atop_carbon_star_co = 1.0d0
