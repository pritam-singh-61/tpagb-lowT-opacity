!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Standard run_star_extra routines for TP-AGB modelling
      ! TDU resolution routines: Rees, Izzard & Karakas (2024), MNRAS 527, 9643, doi:10.1093/mnras/stad3690
      ! Routines that avoid He-shell and envelope instabilities: Rees & Izzard (2024), MNRAS 531, 4033,
      !   doi:10.1093/mnras/stae1387
      ! These files started from the MESA inlists and run_star_extras released with Huscher et al. (2025, ApJ 993, 16),
      !   https://zenodo.org/records/17635255. The changes made for this grid are listed in the README.
      ! evol_phase = s% x_integer_ctrl(2)
      ! evol_phase = 1 for MS
      ! evol_phase = 2 for GB
      ! evol_phase = 3 for CHeB
      ! evol_phase = 4 for EAGB
      ! evol_phase = 5 for TPAGB
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   subroutine extras_controls(id, ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         ! this is the place to set any procedure pointers you want to change
         ! e.g., other_wind, other_mixing, other_energy  (see star_data.inc)


         ! the extras functions in this file will not be called
         ! unless you set their function pointers as done below.
         ! otherwise we use a null_ version which does nothing (except warn).

         s% extras_startup => extras_startup
         s% extras_start_step => extras_start_step
         s% extras_check_model => extras_check_model
         s% extras_finish_step => extras_finish_step
         s% extras_after_evolve => extras_after_evolve
         s% how_many_extra_history_columns => how_many_extra_history_columns
         s% data_for_extra_history_columns => data_for_extra_history_columns
         s% how_many_extra_profile_columns => how_many_extra_profile_columns
         s% data_for_extra_profile_columns => data_for_extra_profile_columns

         s% how_many_extra_history_header_items => how_many_extra_history_header_items
         s% data_for_extra_history_header_items => data_for_extra_history_header_items
         s% how_many_extra_profile_header_items => how_many_extra_profile_header_items
         s% data_for_extra_profile_header_items => data_for_extra_profile_header_items

         evol_phase = s% x_integer_ctrl(2)
         select case(evol_phase)

         case(1)
         ! convective penetration
         s% other_adjust_mlt_gradT_fraction => adjust_mlt_gradT_fraction_conv_pen

         case(4,5)
         s% other_wind => vassilliadis_wood_wind
         s% other_alpha_mlt => other_alpha_mlt_prevent_FeI
         s% other_eps_grav => other_eps_grav_prevent_HRI
         s% other_timestep_limit => other_timestep_limit_resolve_TDU
 !--------- for double exponential overshoot (s-process) -----------------------
         ! include 'overshoot_dbl_exp/overshoot_dbl_exp_extras_controls.inc'
 !-------------------------------------------------------------------------------

         end select

	 ! Optional and switched off here. The two scalings below set alpha_MLT from the metallicity and the Blocker eta
         ! from the initial mass and metallicity. They follow Huscher et al. (2025), who scale both parameters to match
         ! carbon star luminosities and hydrodynamic simulations. To use them, remove the leading ! on the two
         ! assignments; they then override mixing_length_alpha and Blocker_scaling_factor from the inlists.
         ! This grid keeps both fixed through inlist_common instead.
	 ! alpha_MLT scaled with metallicity (Huscher et al. 2025)
         !s% mixing_length_alpha = 2.3 - 20 * (s% initial_z - 0.0001)
         ! Print debug info
         !write(*,*) 'Initial Metallicity (Z):', s% initial_z, ' -> Setting mixing_length_alpha to:', s% mixing_length_alpha, '(see agb_run_star_extras.inc)'

	 ! Blocker eta scaled with initial mass and metallicity (Huscher et al. 2025)
         !s% Blocker_scaling_factor = (s% initial_mass / 12.0) * (s% initial_z)**0.3
         ! Print debug info
         !write(*,*) 'Initial Mass:', s% initial_mass, ' -> Setting Blocker_scaling_factor to:', s% Blocker_scaling_factor, '(see agb_run_star_extras.inc)'

      end subroutine extras_controls


      ! Runs at the start or restart of a run. Sets up the C/O bookkeeping of the adaptive opacities (last_compiled_co.txt and the
      ! C/O window), puts back the TP-AGB controls after a restart, and initialises GYRE with its constants and arrays.
      subroutine extras_startup(id, restart, ierr)
         integer, intent(in) :: id
         logical, intent(in) :: restart
         integer, intent(out) :: ierr
         integer :: unit_file, ios
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         if (s% x_logical_ctrl(3)) then
            ! make sure LOGS/ exists before any file is opened in it
            call execute_command_line('mkdir -p LOGS', wait=.true.)

            if (.not. restart) then
               ! Initialize last_compiled_co file for a fresh run
               open(newunit=unit_file, file='LOGS/last_compiled_co.txt', status='replace', action='write', iostat=ios)
               if (ios /= 0) then
                  write(*,*) 'ERROR: cannot create LOGS/last_compiled_co.txt'
                  ierr = -1
                  return
               end if
               write(unit_file, '(ES24.16)') -1.0d0
               close(unit_file)
               last_compiled_co = -1.0d0

               co_history(:) = 0.0d0
               model_history(:) = 0
               age_history(:) = 0.0d0
               history_pointer = 0
               models_in_buffer = 0

            else
               last_compiled_co = -1.0d0
               open(newunit=unit_file, file='LOGS/last_compiled_co.txt', status='old', action='read', iostat=ios)
               if (ios == 0) then
                  read(unit_file, *, iostat=ios) last_compiled_co
                  if (ios /= 0) last_compiled_co = -1.0d0
                  close(unit_file)
               end if
               !co_history(:) = 0.0d0
               !model_history(:) = 0
               !age_history(:) = 0.0d0
               !history_pointer = 0
               !models_in_buffer = 0
            end if
         end if

         select case(evol_phase)
         case(5)
            if (.not. restart) then
               s% ixtra(ix_TP_count) = 1
            !    s% lxtra(lx_keep_hydro_off) = .false.
            !    s% lxtra(lx_hydro_on) = .false.
               s% lxtra(lx_in_LHe_peak) = .true.
               s% xtra(x_min_core_mass_after_TDU) = s% he_core_mass
               s% xtra(x_max_core_mass_before_TDU) = s% he_core_mass
               s% xtra(x_interpulse_core_mass_growth) = 1.0
               s% xtra(x_varcontrol_target) = s% varcontrol_target
               s% xtra(x_mesh_dlogX_dlogP_extra) = s% mesh_dlogX_dlogP_extra(1)
               s% xtra(x_conv_env_bot) = 0d0
               s% lxtra(lx_env_overshoot_off) = .false.
            end if
            VCT = s% x_ctrl(1)
            MXP = s% x_ctrl(2)
            envelope_overshooting_scheme = s% overshoot_scheme(2)
            if (restart) then
               ! MESA has re-read the inlist: put back the resolution controls as they were when the photo was
               ! written (photos written before this change hold 0 there, and then the inlist values stay)
               if (s% xtra(x_varcontrol_target) > 0d0) s% varcontrol_target = s% xtra(x_varcontrol_target)
               if (s% xtra(x_mesh_dlogX_dlogP_extra) > 0d0) &
                  s% mesh_dlogX_dlogP_extra(1) = s% xtra(x_mesh_dlogX_dlogP_extra)
               conv_env_bot = s% xtra(x_conv_env_bot)
               if (s% lxtra(lx_env_overshoot_off)) s% overshoot_scheme(2) = ' '
               write(*,*) 'restart: varcontrol_target =', s% varcontrol_target, &
                  '  mesh_dlogX_dlogP_extra(1) =', s% mesh_dlogX_dlogP_extra(1), &
                  '  envelope overshooting off =', s% lxtra(lx_env_overshoot_off)
            end if

!--------- for hdf5 output for MPPNP nugrid post processing ---------
        ! if (s%x_logical_ctrl(2) .eqv. .true.) then
        !     call extras_startup_hdf5(id,restart,ierr)
        ! end if
!---------------------------------------------------------------------

         end select

         ! restart: put back the timestep limit that extras_start_step had set (not saved in photos)
         if (restart .and. s% lxtra(lx_max_years_10)) s% max_years_for_timestep = 10

         ! Initialize GYRE

         call init('gyre.in')

         ! Set constants

         call set_constant('G_GRAVITY', standard_cgrav)
         call set_constant('C_LIGHT', clight)
         call set_constant('A_RADIATION', crad)

         call set_constant('M_SUN', Msun)
         call set_constant('R_SUN', Rsun)
         call set_constant('L_SUN', Lsun)

         call set_constant('GYRE_DIR', TRIM(mesa_dir)//'/gyre/gyre')

         !! changed all from 50 (from Dora's project) to 10

         allocate(inertias(10))
         allocate(etas(10))
         allocate(freq(10))
         allocate(frequencies(2,10))



      end subroutine extras_startup


      ! Runs at the start of every step. Clears the GYRE results of the previous step, cuts the timestep to 10 years
      ! while the model is inside the observed Teff and L box, and eases the controls at He ignition and C burning.
      integer function extras_start_step(id)
         integer, intent(in) :: id
         integer :: ierr
         integer :: k !, nz
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         gyre_has_run = .false.

         do k = 1, 10 !50
            frequencies(1,k) = 0   !! l = 0 ! radial
            frequencies(2,k) = 0   !! l = 1 ! dipole
            inertias(k) = 0

            !! initialize array for etas and freq
            etas(k) = 0
            freq(k) = 0
         end do



        !! a timestep limit could go here; the luminosity band is the first thing to try
        !
        ! type(mode_t), intent(in) :: md

        !! the star data structure is defined in star_data/public/star_data_def.inc of the MESA source

        obs_Teff_min = s% x_ctrl(7)
        obs_Teff_max = s% x_ctrl(8)
        obs_L_min = s% x_ctrl(9)
        obs_L_max = s% x_ctrl(10)

        if (  (s% Teff >= obs_Teff_min) .and. &
              (s% Teff <= obs_Teff_max) .and. &
              (s% L( s% nz ) >= obs_L_min) .and. &
              (s% L( s% nz) <= obs_L_max) ) then

            write(*,*) 'model within the observational bounds; reducing timestep to 10 years...'
            s%max_years_for_timestep = 10
            s% lxtra(lx_max_years_10) = .true.
        endif


         extras_start_step = 0

         select case(evol_phase)
         case(2)
            ! controls to convergence degenerate stars through He flash
            if ((s%center_degeneracy > 5.0) .and. (s% use_gold_tolerances .eqv. .true.)) then
               write(*,*) 'easing controls to get through degenerate ignition'
               s% convergence_ignore_equL_residuals = .true.
               s% use_gold_tolerances = .false.
               s% use_gold2_tolerances = .false.
               s% varcontrol_target = 1d-3
            end if

         case(4)
            ! relax timestep controls to get through carbon burning
               if (s%co_core_mass>1.0) then
                  s% varcontrol_target = 1d-3
                  s% delta_lgL_He_limit = 0.025
                  s% lgL_He_burn_min = 2.5
               end if

               ! relax timestep controls for massive AGB stars
               if (s%co_core_mass>0.8) then
                  s% dX_limit_species(1) = 'h1'
                  s% dX_limit_min_X(1) = 1d99
                  s% dX_limit(1) = 1d99
                  s% dX_div_X_limit_min_X(1) = 1d-3
                  s% dX_div_X_limit(1) = 0.9d0
               end if

         end select
      end function extras_start_step


      ! returns either keep_going, retry, or terminate.
      integer function extras_check_model(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s

         integer, parameter :: max_steps = 1000
         real(dp), save :: mass_history(max_steps) = 0.0d0
         integer, save :: step_counter = 0
         real(dp), parameter :: mass_tol = 1d-6  ! Small tolerance to detect changes; i.e. 0.00001 solar masses

         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         extras_check_model = keep_going

	 ! THE FOLLOWING ADDS AN ADDITIONAL STOPPING CRITERIA. IF THE MODEL MAKES VIRTUALLY NO
	 ! PROGRESS WITHIN A CHOSEN # OF TIMESTEPS, STOP IT SO IT ISN'T RUNNING MEANINGLESSLY.
         ! If we are in TPAGB phase, then prevent max_steps going by with virtually no change in mass
         if (evol_phase == 5) then

         ! Store current mass
         step_counter = step_counter + 1
         if (step_counter > max_steps) then
            step_counter = 1
         endif
         mass_history(step_counter) = s% star_mass

         ! Check for no change in mass over max_steps; need evolved model number to avoid MS, RGB, etc
         if (step_counter == max_steps) then
            write(*,*) 'Reached', max_steps, ' steps! Difference in mass: ', (mass_history(1) - mass_history(max_steps)), ' To keep running, progress must be greater than: ', mass_tol
            if (abs(mass_history(1) - mass_history(max_steps)) < mass_tol) then
               write(*,*) 'Stopping: Total mass unchanged for', max_steps, 'timesteps'
               extras_check_model = terminate
               s% termination_code = t_xtra1
               termination_code_str(t_xtra1) = 'Total mass unchanged for too many steps. Stopping.'
            endif
          endif

         endif


         if (s% x_logical_ctrl(1)) then
            call run_gyre(id, ierr)
         endif


         ! if you want to check multiple conditions, it can be useful
         ! to set a different termination code depending on which
         ! condition was triggered.  MESA provides 9 customizeable
         ! termination codes, named t_xtra1 .. t_xtra9.  You can
         ! customize the messages that will be printed upon exit by
         ! setting the corresponding termination_code_str value.
         ! termination_code_str(t_xtra1) = 'my termination condition'

         ! by default, indicate where (in the code) MESA terminated
         if (extras_check_model == terminate) s% termination_code = t_extras_check_model
      end function extras_check_model


      ! Number of extra columns written to history.data.
      integer function how_many_extra_history_columns(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         how_many_extra_history_columns = 16
         select case(evol_phase)
         case(5)
            how_many_extra_history_columns = 29
         end select

      end function how_many_extra_history_columns


      ! Names and values of the extra history.data columns.
      subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
         integer, intent(in) :: id, n
         character (len=maxlen_history_column_name) :: names(n)
         real(dp) :: vals(n)
         integer :: k
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         real(dp) :: alpha_mlt_max, min_beta
         real(dp) :: c13_eff_pocket, c13_pocket_width
         integer :: i
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         ! note: do NOT add the extras names to history_columns.list
         ! the history_columns.list is only for the built-in history column options.
         ! it must not include the new column names you are adding here.


         !! GYRE stuff
         do k = 1, 10
            write (names(k),    '(A,I0)') 'nu_radial_', k-1
           ! write (names(k+50), '(A,I0)') 'nu_dipole_', k
        end do

        write( names(11),  '(A,I0)') 'gamma1_top'
        vals(11) = s% gamma1(s% nz)
        write( names(12),  '(A,I0)') 'gamma1_bottom'
        vals(12) = s% gamma1(1)  !! gamma1 of the surface cell (MESA index 1)
        !write(*,*) 'gamma1_top, gamma1_bottom', s% gamma1(s% nz), s% gamma1(1)

         ! do k = 51, 100
        !     write (names(k), '(A,I0)') 'eta_radial_', k-51
        ! end do
         !! remove dipoles; not necessary and causes crash on the RGB
         if (s%x_logical_ctrl(1)) then
            ! save the frequencies of the radial and dipole modes

           !! ensure that GYRE is being run at every timestep
           if (.NOT. gyre_has_run) then
              write(*,*) 'calling run_gyre'
               call run_gyre(id, ierr)
           endif

            ! save the frequencies of the radial (not dipole) modes
            do k = 1, 10
            !    vals(k)    = frequencies(1, k)     ! frequencies for l=1 only (?) -- so this was a normalized frequency in uHz for Earl's minilab3
            !   vals(k)    = freq(k)          ! the real part of the frequency -- in general it's a complex number
               vals(k) = frequencies(1, k)
            end do

         else
            ! write out zeros for the 2*50 columns
            do k = 1, 10 !100
                vals(k) = -99
            end do

         endif



         call calc_alpha_mlt_max(s,alpha_mlt_max)

         names(13) = 'alpha_mlt_max'
         vals(13) = alpha_mlt_max

         names(14) = 'alpha_mlt_surface'
         vals(14) = s% alpha_mlt(1)

         call calc_min_beta(s,min_beta)
         names(15) = 'min_beta'
         vals(15) = min_beta

         names(16) = 'varcontrol'
         vals(16) = s% varcontrol_target

         select case(evol_phase)
         case(5)

         names(17) = 'conv_env_bot'
         vals(17) = conv_env_bot

         names(18) = 'TP_count'
         vals(18) = s% ixtra(ix_TP_count)

         names(19) = 'PDCZ_overshoot'
         vals(19) = s% overshoot_f(1)

         names(20) = 'CE_overshoot'
         vals(20) = s% overshoot_f(2)

         names(21) = 'lambda_DUP'
         if (s% lxtra(lx_in_LHe_peak) .eqv. .true.) then
             vals(21) = (s% xtra(x_max_core_mass_before_TDU)-s%he_core_mass)/ s% xtra(x_interpulse_core_mass_growth)
         else
             vals(21) = 0
         end if

         names(22) = 'mesh_dlogX_dlogP_extra'
         vals(22) = s% mesh_dlogX_dlogP_extra(1)

         call calc_c13_pocket_mass(s,c13_eff_pocket,c13_pocket_width)

         names(23) = 'c13_eff_pocket_mass'
         vals(23) = c13_eff_pocket

         names(24) = 'c13_pocket_width'
         vals(24) = c13_pocket_width

         !coordinate at bottom of all mixing in envelope
         do i = s%num_mixing_regions,1,-1
             if (s%m(s%mixing_region_bottom(i))/Msun>s%he_core_mass) exit
         end do

         names(25) = 'env_mix_bot'
         vals(25) = s%m(s%mixing_region_bottom(i))/Msun

         names(26) = 'env_mix_bot_temp'
         vals(26) = s%T(s%mixing_region_bottom(i))

         names(27) = 'logP'
         vals(27) = logP

         names(28) = 'central_degeneracy'
         vals(28) = s% center_degeneracy

         names(29) = 'max_degeneracy'
         vals(29) = MAXVAL(s% eta)

         end select


      end subroutine data_for_extra_history_columns


      ! Number of extra columns written to the profiles.
      integer function how_many_extra_profile_columns(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         how_many_extra_profile_columns = 3
      end function how_many_extra_profile_columns


      ! Names and values of the extra profile columns.
      subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
         integer, intent(in) :: id, n, nz
         character (len=maxlen_profile_column_name) :: names(n)
         real(dp) :: vals(nz,n)
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         integer :: k
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         ! note: do NOT add the extra names to profile_columns.list
         ! the profile_columns.list is only for the built-in profile column options.
         ! it must not include the new column names you are adding here.

         ! here is an example for adding a profile column
         !if (n /= 1) stop 'data_for_extra_profile_columns'
         !names(1) = 'beta'
         !do k = 1, nz
         !   vals(k,1) = s% Pgas(k)/s% P(k)
         !end do

         names(1) = 'beta'
         do k = 1, nz
             vals(k,1) = s% Pgas(k)/s% Peos(k)
         end do

         names(2) = 'alpha_mlt'
         do k = 1, nz
             vals(k,2) = s% alpha_mlt(k)
         end do

         names(3) = 'eps_grav_ad'
         do k = 1, nz
            vals(k,3) = s% eps_grav_ad(k) %val
         end do

        ! bug with this quantity
        !  names(4) = 'eta'
        !  do k = 1, nz
        !     vals(k,1) = s% eta(k)
        !  end do

      end subroutine data_for_extra_profile_columns


      ! Number of extra items in the history.data header.
      integer function how_many_extra_history_header_items(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         how_many_extra_history_header_items = 0
      end function how_many_extra_history_header_items


      ! Names and values of the extra history.data header items.
      subroutine data_for_extra_history_header_items(id, n, names, vals, ierr)
         integer, intent(in) :: id, n
         character (len=maxlen_history_column_name) :: names(n)
         real(dp) :: vals(n)
         type(star_info), pointer :: s
         integer, intent(out) :: ierr
         ierr = 0
         call star_ptr(id,s,ierr)
         if(ierr/=0) return

         ! here is an example for adding an extra history header item
         ! also set how_many_extra_history_header_items
         ! names(1) = 'mixing_length_alpha'
         ! vals(1) = s% mixing_length_alpha

      end subroutine data_for_extra_history_header_items


      ! Number of extra items in the profile headers.
      integer function how_many_extra_profile_header_items(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         how_many_extra_profile_header_items = 0
      end function how_many_extra_profile_header_items


      ! Names and values of the extra profile header items.
      subroutine data_for_extra_profile_header_items(id, n, names, vals, ierr)
         integer, intent(in) :: id, n
         character (len=maxlen_profile_column_name) :: names(n)
         real(dp) :: vals(n)
         type(star_info), pointer :: s
         integer, intent(out) :: ierr
         ierr = 0
         call star_ptr(id,s,ierr)
         if(ierr/=0) return

         ! here is an example for adding an extra profile header item
         ! also set how_many_extra_profile_header_items
         ! names(1) = 'mixing_length_alpha'
         ! vals(1) = s% mixing_length_alpha

      end subroutine data_for_extra_profile_header_items


      ! returns either keep_going or terminate.
      ! note: cannot request retry; extras_check_model can do that.

      integer function extras_finish_step(id)
         integer, intent(in) :: id
         integer :: ierr, id_c12, id_c13, id_c14, id_o16, id_o17, id_o18
         integer :: idx_c12, idx_c13, idx_c14, idx_o16, idx_o17, idx_o18
         integer :: unit_log, unit_flag, ios
         real(dp) :: current_co, surf_c, surf_o
         real(dp) :: co_min, co_max, co_mean, fractional_change
         logical :: is_stable, should_trigger
         integer :: oldest_ptr, rollback_target_model, logged_model_num
         real(dp) :: logged_star_age
         type (star_info), pointer :: s
         logical :: do_termination
         character(len=50) :: do_termination_code_str
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         extras_finish_step = keep_going

         do_termination = .false.
         do_termination_code_str = ''

         ! (also here, after the step was accepted, in case a retry undid the flag set in extras_start_step)
         if (s% max_years_for_timestep == 10d0) s% lxtra(lx_max_years_10) = .true.

         ! to save a profile,
            ! s% need_to_save_profiles_now = .true.
         ! to update the star log,
            ! s% need_to_update_history_now = .true.

         select case(evol_phase)
         case(4)
            call check_for_onset_TPs(s,do_termination,do_termination_code_str)

         case(5)
         ! check if TP started
         call check_for_TP(s)

         ! turn hydro on or off
         !call control_hydro(id,s,ierr)

         ! resolve TDU
         call resolve_TDU(s,ierr)

         ! turn off envelope overshooting for HTDU
         call check_for_HTDU(s,ierr)

         ! keep the resolution controls in xtra/lxtra (saved in every photo) so a restart continues with them
         s% xtra(x_varcontrol_target) = s% varcontrol_target
         s% xtra(x_mesh_dlogX_dlogP_extra) = s% mesh_dlogX_dlogP_extra(1)
         s% xtra(x_conv_env_bot) = conv_env_bot
         s% lxtra(lx_env_overshoot_off) = (len_trim(s% overshoot_scheme(2)) == 0)


         !terminate TP-AGB when H-rich envelope falls below 20% of current stellar mass (Dotter et al 2016)
         ! if ((s%star_mass-s%he_core_mass)/s%star_mass<0.2) then
         !     do_termination_code_str = 'terminate TP-AGB'
         !     extras_finish_step = terminate
         ! end if

!--------- for hdf5 output for MPPNP nugrid post processing ---------
         ! if (s%x_logical_ctrl(2) .eqv. .true.) then
         !     call extras_finish_step_hdf5(id)
         ! end if
!--------------------------------------------------------------------
         end select

         if (do_termination .eqv. .True.) then
            termination_code_str(t_xtra1) = do_termination_code_str
            s% termination_code = t_xtra1
            extras_finish_step = terminate
         end if

         ! see extras_check_model for information about custom termination codes
         ! by default, indicate where (in the code) MESA terminated
        !  if (extras_finish_step == terminate) s% termination_code = t_extras_finish_step

        ! ----------------------------------------------
         ! ADAPTIVE OPACITY TABLE GENERATION GATEWAY
         ! ---------------------------------------------
         if (s% x_logical_ctrl(3)) then
            id_c12 = get_nuclide_index('c12')
            id_c13 = get_nuclide_index('c13')
            id_c14 = get_nuclide_index('c14')
            id_o16 = get_nuclide_index('o16')
            id_o17 = get_nuclide_index('o17')
            id_o18 = get_nuclide_index('o18')

            idx_c12 = 0; idx_c13 = 0; idx_c14 = 0
            idx_o16 = 0; idx_o17 = 0; idx_o18 = 0

            if (id_c12 > 0) idx_c12 = s% net_iso(id_c12)
            if (id_c13 > 0) idx_c13 = s% net_iso(id_c13)
            if (id_c14 > 0) idx_c14 = s% net_iso(id_c14)
            if (id_o16 > 0) idx_o16 = s% net_iso(id_o16)
            if (id_o17 > 0) idx_o17 = s% net_iso(id_o17)
            if (id_o18 > 0) idx_o18 = s% net_iso(id_o18)

            surf_c = 0.0d0
            if (idx_c12 > 0) surf_c = surf_c + (s% xa(idx_c12, 1) / 12.0d0)
            if (idx_c13 > 0) surf_c = surf_c + (s% xa(idx_c13, 1) / 13.0d0)
            if (idx_c14 > 0) surf_c = surf_c + (s% xa(idx_c14, 1) / 14.0d0)

            surf_o = 0.0d0
            if (idx_o16 > 0) surf_o = surf_o + (s% xa(idx_o16, 1) / 16.0d0)
            if (idx_o17 > 0) surf_o = surf_o + (s% xa(idx_o17, 1) / 17.0d0)
            if (idx_o18 > 0) surf_o = surf_o + (s% xa(idx_o18, 1) / 18.0d0)

            if (surf_o > 0.0d0) then
               current_co = surf_c / surf_o
            else
               current_co = 0.0d0
            endif

            history_pointer = mod(history_pointer, stability_window_size) + 1
            co_history(history_pointer) = current_co
            model_history(history_pointer) = s% model_number
            age_history(history_pointer) = s% star_age

            if (models_in_buffer < stability_window_size) then
               models_in_buffer = models_in_buffer + 1
            endif

            if (models_in_buffer >= stability_window_size) then
               co_min = MINVAL(co_history)
               co_max = MAXVAL(co_history)
               co_mean = SUM(co_history) / real(stability_window_size, dp)

               is_stable = ((co_max - co_min) < 0.005d0)

               fractional_change = (co_mean - last_compiled_co) / abs(last_compiled_co)
               should_trigger = (fractional_change > relative_threshold)



               if (is_stable .and. should_trigger) then

                  oldest_ptr = mod(history_pointer, stability_window_size) + 1
                  rollback_target_model = model_history(oldest_ptr)

                  logged_model_num = rollback_target_model
                  logged_star_age = age_history(oldest_ptr)

                  write(*,*) ' '
                  write(*,*) '==================================================='
                  write(*,*) 'STABLE C/O STATE DETECTED ACROSS WINDOW.'
                  write(*,*) 'Previous Compiled C/O:  ', last_compiled_co
                  write(*,*) 'New Stabilized C/O:     ', co_mean
                  write(*,*) 'Rolling back by models: ', stability_window_size
                  write(*,*) 'Re-synthesizing low-T opacity grids...'
                  write(*,*) '==================================================='

                  open(newunit=unit_log, file='LOGS/opacity_trigger_log.txt', position='append', status='old', iostat=ios)
                  if (ios /= 0) then
                     open(newunit=unit_log, file='LOGS/opacity_trigger_log.txt', status='replace', action='write')
                  endif

                  write(unit_log, '(I10, 1x, E24.16, 1x, F8.4, 1x, F8.4)') &
                     logged_model_num, logged_star_age, last_compiled_co, co_mean
                  close(unit_log)

                  call write_surface_abundance(id, ierr)

                  if (ierr == 0) then
                     last_compiled_co = co_mean
                     co_history(:) = co_mean

                     open(newunit=unit_flag, file='LOGS/opacity_trigger_active.flag', status='replace', action='write')
                        write(unit_flag, *) 'TRIGGERED'
                     close(unit_flag)

                     s% termination_code = t_xtra1
                     termination_code_str(t_xtra1) = 'OPACITY_REBUILD_TRIGGERED'
                     extras_finish_step = terminate

                  else
                     write(*,*) 'WARNING: Opacity code execution failed!'
                  endif
               endif
            endif
         endif

         if (extras_finish_step == terminate .and. s% termination_code == 0) then
            s% termination_code = t_extras_finish_step
         end if

      end function extras_finish_step


      ! Called when the run ends. Nothing is done here.
      subroutine extras_after_evolve(id, ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
      end subroutine extras_after_evolve

