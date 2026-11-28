! ***********************************************************************
!
!   Copyright (C) 2010-2019  Bill Paxton & The MESA Team
!
!   this file is part of mesa.
!
!   mesa is free software; you can redistribute it and/or modify
!   it under the terms of the gnu general library public license as published
!   by the free software foundation; either version 2 of the license, or
!   (at your option) any later version.
!
!   mesa is distributed in the hope that it will be useful, 
!   but without any warranty; without even the implied warranty of
!   merchantability or fitness for a particular purpose.  see the
!   gnu library general public license for more details.
!
!   you should have received a copy of the gnu library general public license
!   along with this software; if not, write to the free software
!   foundation, inc., 59 temple place, suite 330, boston, ma 02111-1307 usa
!
! ***********************************************************************
 
      module run_star_extras

      use star_lib
      use star_def
      use const_def
      use math_lib
      use chem_def
      
      use gyre_mesa_m
      
      implicit none

      integer :: evol_phase
      
      real(dp), allocatable, save :: frequencies(:,:)
      real(dp), allocatable, save :: inertias(:)
      real(dp), allocatable, save :: etas(:)
      real(dp), allocatable, save :: freq(:)
      real(dp), allocatable, save :: xi_r_radial(:)
      ! real(dp), allocatable, save :: xi_r_dipole(:)
      logical, save :: gyre_has_run
      
      real(dp) :: obs_Teff_min, obs_Teff_max, obs_L_min, obs_L_max
      
      
      
      integer, parameter :: stability_window_size = 200
      real(dp), parameter :: relative_threshold = 0.02d0
      real(dp), save :: last_compiled_co = -1.0d0
      real(dp), save :: co_history(stability_window_size) = 0.0d0
      integer, save :: model_history(stability_window_size) = 0
      real(dp), save :: age_history(stability_window_size) = 0.0d0
      integer, save :: history_pointer = 0
      integer, save :: models_in_buffer = 0



      include 'agb/agb_params.inc'
      
      ! these routines are called by the standard run_star check_model
      contains

      include 'agb/mixing_routines.inc'
      include 'agb/agb_routines.inc'
      include 'agb/agb_run_star_extras.inc'
      
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !
      ! GYRE on the fly: radial modes are computed inside the MESA run, not in a later post-processing step.
      ! The set-up follows Joyce et al. (2024), ApJ 971, 186, doi:10.3847/1538-4357/ad534a.
      ! GYRE: Townsend & Teitler (2013), MNRAS 435, 3406.
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      subroutine run_gyre (id, ierr)

         integer, intent(in)  :: id
         integer, intent(out) :: ierr

         real(dp), allocatable :: global_data(:)
         real(dp), allocatable :: point_data(:,:)
         integer               :: ipar(0)
         real(dp)              :: rpar(0)
         integer               :: k, l_idx
         
         ierr = 0
         
         if (allocated(frequencies)) then
            do l_idx = 1, size(frequencies, 1)
               do k = 1, size(frequencies, 2)
                  frequencies(l_idx, k) = -99
               end do
            end do
         end if

         ! Pass model data to GYRE
         call star_get_pulse_data(id, 'GYRE', .FALSE., .TRUE., .TRUE., &
              global_data, point_data, ierr)
         if (ierr /= 0) then
            print *,'Failed when calling star_get_pulse_data'
            return
         end if

         call set_model(global_data, point_data, 101)

         ! Run GYRE to get modes

         call get_modes(0, process_mode, ipar, rpar)
         call get_modes(1, process_mode, ipar, rpar)

         gyre_has_run = .true.

      contains

         ! GYRE calls this for every mode it finds. It keeps the frequency (Hz) of the radial modes with n_p from 1 to 10,
         ! and the radial displacement eigenfunction of the radial order set in x_integer_ctrl(1).
         subroutine process_mode (md, ipar, rpar, retcode)


            type(mode_t), intent(in) :: md
            !integer :: md
            integer, intent(inout)   :: ipar(:)
            real(dp), intent(inout)  :: rpar(:)
            integer, intent(out)     :: retcode
            integer :: k !, n



            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return

            if (md%n_p >= 1 .and. md%n_p <= 10 .and. (md%l == 0) ) then

                ! Print out degree, radial order, mode inertia, and frequency

                !! eta should be nonzero only during the instibality strip
                ! print *, '  (1)  Found mode: l, n_p, n_g, E, nu, eta =      ', &
                !     md%l, md%n_p, md%n_g, md%E_norm(), REAL(md%freq('HZ')),  &
                !     md%eta()


                ! if (md%l == 0) then ! radial modes 
                !     print *, '  (2)  Found mode: l, n_p, n_g, E, nu, diff_nu, eta = ', &
                !     md%l, md%n_p, md%n_g, md%E_norm(), REAL(md%freq('HZ')), &
                !     (md%freq('UHZ') - s% nu_max) / s% delta_nu !, &
                !   !  md%eta()

                ! print*, '---------------'

                    frequencies(md%l+1, md%n_p) = md% freq('HZ') !(md%freq('UHZ') - s% nu_max) / s% delta_nu

                    !! the REAL part of the frequency in Hz
                    !freq(md%n_p) = md%freq('HZ')
                    !! populate eta analogously to frequencies and inertia
                    !etas(md%n_p) = md%eta()

                    if (md%n_p == s% x_integer_ctrl(1)) then ! store the eigenfunction 
                      
                       if (allocated(xi_r_radial)) deallocate(xi_r_radial)
                       allocate(xi_r_radial(md%n))

                       do k = 1, md%n
                          xi_r_radial(k) = md%xi_r(k)
                       end do
                
                       xi_r_radial = xi_r_radial(md%n:1:-1)
                    
                    end if

                ! end if
            end if

            retcode = 0
         end subroutine process_mode
      end subroutine run_gyre
     
      ! Writes the surface composition and the initial and surface metallicity to src/surface_composition.txt,
      ! which update-opacities reads to build the next set of tables.
      subroutine write_surface_abundance(id, ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         integer :: unit_out, ios, j, chem_idx
         type (star_info), pointer :: s

         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         ! Open surface composition file for Python to read
         open(newunit=unit_out, file='src/surface_composition.txt', status='replace', action='write', iostat=ios)
         if (ios /= 0) then
            write(*,*) 'Error: Cannot write src/surface_composition.txt!'
            ierr = -1
            return
         end if

         ! Write surface metallicity and initial metallicity headers
         write(unit_out, '(A,1x,ES24.16)') '# Z_zone', s% Z(1)
         write(unit_out, '(A,1x,ES24.16)') '# Z_init', s% initial_z

         ! Loop over active network species in the outermost zone (j = 1)
         do j = 1, s% species
            chem_idx = s% chem_id(j)
            if (chem_idx > 0) then
               write(unit_out, '(A,1x,ES24.16)') TRIM(chem_isos% name(chem_idx)), s% xa(j, 1)
            end if
         end do

         close(unit_out)
         write(*,*) 'Successfully wrote surface composition and initial Z to src/surface_composition.txt'
      end subroutine write_surface_abundance

      end module run_star_extras
      
