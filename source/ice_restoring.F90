!  SVN:$Id$
!=======================================================================
!
! Reads and interpolates forcing data for atmosphere and ocean quantities.
!
! authors: Elizabeth C. Hunke, LANL

      module ice_restoring

      use ice_kinds_mod
      use ice_blocks, only: nx_block, ny_block
      use ice_domain_size, only: ncat, max_blocks, max_ntrcr
      use ice_forcing, only: trestore, trest
      use ice_itd, only: aggregate
      use ice_state, only: aicen, vicen, vsnon, trcrn, ntrcr, bound_state, &
                           aice_init, aice0, aice, vice, vsno, trcr,       &
                           trcr_depend, uvel, vvel, strength
      use ice_timers, only: ice_timer_start, ice_timer_stop, timer_bound

      implicit none
      private
      public :: ice_HaloRestore_init, ice_HaloRestore, ice_bdy_init, &
                ice_bdy_velocity
      save

      logical (kind=log_kind), public :: &
         restore_ice             , & ! restore ice state if true
         open_bdy_outflow            ! treat all 'closed' boundaries as 'open'

      ! type of each domain boundary for the ice (namelist):
      ! 'closed' - no ice crosses the boundary; with restore_ice the edge
      !            row is restored to aice_ext/hice_ext on inflow
      ! 'open'   - as 'closed', but ice can leave on outflow
      ! 'forced' - as 'open', and the ice velocity on the edge row is
      !            prescribed by uvel_ext/vvel_ext where aice_ext > puny
      !            (on outflow it is never slower than the model's)
      character (len=char_len), public :: &
         ice_bdy_west, ice_bdy_east, ice_bdy_south, ice_bdy_north

      ! boundary flags, index 1:4 = west, east, south, north
      logical (kind=log_kind), dimension(4), public :: &
         bdy_outflow , & ! ice can leave through the boundary
         bdy_forced      ! ice velocity prescribed from external data

      ! corners where the external ice velocity may be prescribed on forced
      ! boundaries (1 or 0): the corner and its two neighbours along the
      ! boundary are ocean, so that no adjacent edge-row cell touches land
      real (kind=dbl_kind), dimension (:,:,:), allocatable :: &
         fmask_x , & ! neighbours along x (south and north boundaries)
         fmask_y     ! neighbours along y (west and east boundaries)

      !-----------------------------------------------------------------
      ! state of the ice for each category
      !-----------------------------------------------------------------

      real (kind=dbl_kind), dimension (:,:,:,:), allocatable :: &
         aicen_rest , & ! concentration of ice
         vicen_rest , & ! volume per unit area of ice          (m)
         vsnon_rest     ! volume per unit area of snow         (m)

      real (kind=dbl_kind), dimension (:,:,:,:,:), allocatable :: &
         trcrn_rest     ! tracers

!! Moved restore_ic from ice_HaloRestore_init and changed to 'file' 2019/1/9
      character (len=7), parameter :: &
         restore_ic = 'file'

!=======================================================================

      contains

!=======================================================================

!  Allocates and initializes arrays needed for restoring the ice state 
!  in cells surrounding the grid.


 subroutine ice_HaloRestore_init

      use ice_blocks, only: block, get_block, nblocks_x, nblocks_y
      use ice_communicate, only: my_task, master_task
      use ice_constants, only: c0
      use ice_domain, only: ew_boundary_type, ns_boundary_type, &
          nblocks, blocks_ice
      use ice_fileunits, only: nu_diag
      use ice_grid, only: tmask
      use ice_flux, only: sst, Tf, Tair, salinz, Tmltz
      use ice_itd, only: aggregate
      use ice_restart_shared, only: restart_ext
      use ice_state, only: aice_ext, hice_ext
      use ice_exit, only: abort_ice

   integer (int_kind) :: &
     i,j,iblk,nt,n,      &! dummy loop indices
     ilo,ihi,jlo,jhi,    &! beginning and end of physical domain
     iglob(nx_block),    &! global indices
     jglob(ny_block),    &! global indices
     iblock, jblock,     &! block indices
     ibc,                &! ghost cell column or row
     npad                 ! padding column/row counter

!! Moved restore_ic to top 2019/1/9
!   character (len=7), parameter :: &
!! Changed restore_ic from 'initial' to 'defined' 2018/11/2
!     restore_ic = 'defined' ! otherwise restore to initial ice state
!     restore_ic = 'initial' ! restore to initial ice state

   type (block) :: &
     this_block  ! block info for current block

   if ((bdy_outflow(1) .or. bdy_outflow(2)) .and. &
       trim(ew_boundary_type) /= 'open') call abort_ice( &
      'ice_HaloRestore_init: open/forced west/east ice boundaries '// &
      'require ew_boundary_type = open')
   if ((bdy_outflow(3) .or. bdy_outflow(4)) .and. &
       trim(ns_boundary_type) /= 'open') call abort_ice( &
      'ice_HaloRestore_init: open/forced south/north ice boundaries '// &
      'require ns_boundary_type = open')

   if (.not. restore_ice) return

   if (ew_boundary_type == 'open' .and. &
       ns_boundary_type == 'open' .and. .not.(restart_ext)) then
      if (my_task == master_task) write (nu_diag,*) &
            'WARNING: Setting restart_ext = T for open boundaries'
      restart_ext = .true.
   endif

   allocate (aicen_rest(nx_block,ny_block,ncat,max_blocks), &
             vicen_rest(nx_block,ny_block,ncat,max_blocks), &
             vsnon_rest(nx_block,ny_block,ncat,max_blocks), &
             trcrn_rest(nx_block,ny_block,ntrcr,ncat,max_blocks))

!-----------------------------------------------------------------------
! initialize
! halo cells have to be filled manually at this stage
! these arrays could be set to values read from a file...
!-----------------------------------------------------------------------

   if (trim(restore_ic) == 'defined') then

      ! restore to defined ice state
      !$OMP PARALLEL DO PRIVATE(iblk,ilo,ihi,jlo,jhi,this_block, &
      !$OMP                     iglob,jglob,iblock,jblock)
      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)         
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi
         iglob = this_block%i_glob
         jglob = this_block%j_glob
         iblock = this_block%iblock
         jblock = this_block%jblock

         call set_restore_var (nx_block,            ny_block,            &
                               ilo, ihi,            jlo, jhi,            &
                               iglob,               jglob,               &
                               iblock,              jblock,              &
                               Tair (:,:,    iblk), sst  (:,:,    iblk), &
                               Tf   (:,:,    iblk),                      &
                               salinz(:,:,:, iblk), Tmltz(:,:,:,  iblk), &
                               tmask(:,:,    iblk),                      &
                               aicen_rest(:,:,  :,iblk), &
                               trcrn_rest(:,:,:,:,iblk), ntrcr,         &
                               vicen_rest(:,:,  :,iblk), &
                               vsnon_rest(:,:,  :,iblk))
      enddo ! iblk
      !$OMP END PARALLEL DO

!! Added option 'file' 2019/1/9
   else if (trim(restore_ic) == 'file') then
      ! restore to values from external file 
      !$OMP PARALLEL DO PRIVATE(iblk,ilo,ihi,jlo,jhi,this_block, &
      !$OMP                     iglob,jglob,iblock,jblock)
      do iblk = 1, nblocks
         this_block = get_block(blocks_ice(iblk),iblk)         
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi
         iglob = this_block%i_glob
         jglob = this_block%j_glob
         iblock = this_block%iblock
         jblock = this_block%jblock

         call set_restore_var_file (nx_block,       ny_block,            &
                               ilo, ihi,            jlo, jhi,            &
                               iglob,               jglob,               &
                               iblock,              jblock,              &
                               Tair (:,:,    iblk), sst  (:,:,    iblk), &
                               Tf   (:,:,    iblk),                      &
                               salinz(:,:,:, iblk), Tmltz(:,:,:,  iblk), &
                               tmask(:,:,    iblk),                      &
!! Added aice_ext & vicer 2019/1/9
!! Changed vicer to hice_ext 2019/2/14
                               aice_ext(:,:,    iblk),                   &
                               hice_ext(:,:,    iblk),                   &
                               aicen_rest(:,:,  :,iblk), &
                               trcrn_rest(:,:,:,:,iblk), ntrcr,          &
                               vicen_rest(:,:,  :,iblk), &
                               vsnon_rest(:,:,  :,iblk))
      enddo ! iblk
      !$OMP END PARALLEL DO

   else  ! restore_ic

   ! restore to initial ice state

! the easy way
!   aicen_rest(:,:,:,:) = aicen(:,:,:,:)
!   vicen_rest(:,:,:,:) = vicen(:,:,:,:)
!   vsnon_rest(:,:,:,:) = vsnon(:,:,:,:)
!   trcrn_rest(:,:,:,:,:) = trcrn(:,:,1:ntrcr,:,:)

! the more precise way
   !$OMP PARALLEL DO PRIVATE(iblk,ilo,ihi,jlo,jhi,this_block, &
   !$OMP                     i,j,n,nt,ibc,npad)
   do iblk = 1, nblocks
      this_block = get_block(blocks_ice(iblk),iblk)         
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi

      if (this_block%iblock == 1) then              ! west edge
         if (trim(ew_boundary_type) /= 'cyclic') then
            do n = 1, ncat
            do j = 1, ny_block
            do i = 1, ilo
               aicen_rest(i,j,n,iblk) = aicen(ilo,j,n,iblk)
               vicen_rest(i,j,n,iblk) = vicen(ilo,j,n,iblk)
               vsnon_rest(i,j,n,iblk) = vsnon(ilo,j,n,iblk)
               do nt = 1, ntrcr
                  trcrn_rest(i,j,nt,n,iblk) = trcrn(ilo,j,nt,n,iblk)
               enddo
            enddo
            enddo
            enddo
         endif
      endif

      if (this_block%iblock == nblocks_x) then  ! east edge
         if (trim(ew_boundary_type) /= 'cyclic') then
            ! locate ghost cell column (avoid padding)
            ibc = nx_block
            do i = nx_block, 1, -1
               npad = 0
               if (this_block%i_glob(i) == 0) then
                  do j = 1, ny_block
                     npad = npad + this_block%j_glob(j)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do n = 1, ncat
            do j = 1, ny_block
            do i = ihi, ibc
               aicen_rest(i,j,n,iblk) = aicen(ihi,j,n,iblk)
               vicen_rest(i,j,n,iblk) = vicen(ihi,j,n,iblk)
               vsnon_rest(i,j,n,iblk) = vsnon(ihi,j,n,iblk)
               do nt = 1, ntrcr
                  trcrn_rest(i,j,nt,n,iblk) = trcrn(ihi,j,nt,n,iblk)
               enddo
            enddo
            enddo
            enddo
         endif
      endif

      if (this_block%jblock == 1) then              ! south edge
         if (trim(ns_boundary_type) /= 'cyclic') then
            do n = 1, ncat
            do j = 1, jlo
            do i = 1, nx_block
               aicen_rest(i,j,n,iblk) = aicen(i,jlo,n,iblk)
               vicen_rest(i,j,n,iblk) = vicen(i,jlo,n,iblk)
               vsnon_rest(i,j,n,iblk) = vsnon(i,jlo,n,iblk)
               do nt = 1, ntrcr
                  trcrn_rest(i,j,nt,n,iblk) = trcrn(ilo,j,nt,n,iblk)
               enddo
            enddo
            enddo
            enddo
         endif
      endif

      if (this_block%jblock == nblocks_y) then  ! north edge
         if (trim(ns_boundary_type) /= 'cyclic' .and. &
             trim(ns_boundary_type) /= 'tripole' .and. &
             trim(ns_boundary_type) /= 'tripoleT') then
            ! locate ghost cell row (avoid padding)
            ibc = ny_block
            do j = ny_block, 1, -1
               npad = 0
               if (this_block%j_glob(j) == 0) then
                  do i = 1, nx_block
                     npad = npad + this_block%i_glob(i)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do n = 1, ncat
            do j = jhi, ibc
            do i = 1, nx_block
               aicen_rest(i,j,n,iblk) = aicen(i,jhi,n,iblk)
               vicen_rest(i,j,n,iblk) = vicen(i,jhi,n,iblk)
               vsnon_rest(i,j,n,iblk) = vsnon(i,jhi,n,iblk)
               do nt = 1, ntrcr
                  trcrn_rest(i,j,nt,n,iblk) = trcrn(ihi,j,nt,n,iblk)
               enddo
            enddo
            enddo
            enddo
         endif
      endif

   enddo ! iblk
   !$OMP END PARALLEL DO

   endif ! restore_ic

   if (my_task == master_task) &
      write (nu_diag,*) 'ice restoring timescale = ',trestore,' days' 

 end subroutine ice_HaloRestore_init

!=======================================================================

! initialize restoring variables, based on set_state_var
! this routine assumes boundaries are not cyclic

    subroutine set_restore_var (nx_block, ny_block, &
                                ilo, ihi, jlo, jhi, &
                                iglob,    jglob,    &
                                iblock,   jblock,   &
                                Tair,     sst,      &
                                Tf,                 &
                                salinz,   Tmltz,    &
                                tmask,    aicen,    &
                                trcrn,    ntrcr,    &
                                vicen,    vsnon)

! authors: E. C. Hunke, LANL

      use ice_blocks, only: nblocks_x, nblocks_y
      use ice_constants, only: c0, c1, c2, p2, p5, rhoi, rhos, Lfresh, &
           cp_ice, cp_ocn, Tsmelt, Tffresh
      use ice_domain_size, only: nilyr, nslyr, ncat
      use ice_state, only: nt_Tsfc, nt_qice, nt_qsno, nt_sice, nt_fbri, tr_brine
      use ice_itd, only: hin_max
      use ice_therm_mushy, only: enthalpy_mush
      use ice_therm_shared, only: ktherm

      integer (kind=int_kind), intent(in) :: &
         nx_block, ny_block, & ! block dimensions
         ilo, ihi          , & ! physical domain indices
         jlo, jhi          , & !
         iglob(nx_block)   , & ! global indices
         jglob(ny_block)   , & !
         iblock            , & ! block indices
         jblock            , & !
         ntrcr                 ! number of tracers in use

      real (kind=dbl_kind), dimension (nx_block,ny_block), intent(in) :: &
         Tair    , & ! air temperature  (K)
         Tf      , & ! freezing temperature (C) 
         sst         ! sea surface temperature (C) ! currently not used

      real (kind=dbl_kind), dimension (nx_block,ny_block,nilyr), &
         intent(in) :: &
         salinz  , & ! initial salinity profile
         Tmltz       ! initial melting temperature profile

      logical (kind=log_kind), dimension (nx_block,ny_block), &
         intent(in) :: &
         tmask      ! true for ice/ocean cells

      real (kind=dbl_kind), dimension (nx_block,ny_block,ncat), &
         intent(out) :: &
         aicen , & ! concentration of ice
         vicen , & ! volume per unit area of ice          (m)
         vsnon     ! volume per unit area of snow         (m)

      real (kind=dbl_kind), dimension (nx_block,ny_block,ntrcr,ncat), &
         intent(out) :: &
         trcrn     ! ice tracers
                   ! 1: surface temperature of ice/snow (C)

      ! local variables

      integer (kind=int_kind) :: &
         i, j        , & ! horizontal indices
         ij          , & ! horizontal index, combines i and j loops
         ibc         , & ! ghost cell column or row
         npad        , & ! padding column/row counter
         k           , & ! ice layer index
         n           , & ! thickness category index
         it          , & ! tracer index
         icells          ! number of cells initialized with ice

      integer (kind=int_kind), dimension(nx_block*ny_block) :: &
         indxi, indxj    ! compressed indices for cells with restoring

      real (kind=dbl_kind) :: &
         slope, Ti, hbar, &
         ainit(ncat), &  ! initial ice concentration
         hinit(ncat), &  ! initial ice thickness
         hsno_init       ! initial snow thickness

      indxi(:) = 0
      indxj(:) = 0

      !-----------------------------------------------------------------
      ! Initialize restoring variables everywhere on grid
      !-----------------------------------------------------------------

      do n = 1, ncat
         do j = 1, ny_block
         do i = 1, nx_block
            aicen(i,j,n) = c0
            vicen(i,j,n) = c0
            vsnon(i,j,n) = c0
            trcrn(i,j,nt_Tsfc,n) = Tf(i,j)  ! surface temperature 
            if (ntrcr >= 2) then
               do it = 2, ntrcr
                  trcrn(i,j,it,n) = c0
               enddo
            endif
            if (tr_brine) trcrn(i,j,nt_fbri,n) = c1
         enddo
         enddo
      enddo

      !-----------------------------------------------------------------
      ! initial area and thickness in ice-occupied restoring cells
      !-----------------------------------------------------------------

      hbar = c2  ! initial ice thickness
      hsno_init = 0.20_dbl_kind ! initial snow thickness (m)
      do n = 1, ncat
         hinit(n) = c0
         ainit(n) = c0
         if (hbar > hin_max(n-1) .and. hbar < hin_max(n)) then
            hinit(n) = hbar
            ainit(n) = 0.95_dbl_kind ! initial ice concentration
         endif
      enddo

      !-----------------------------------------------------------------
      ! Define cells where ice is placed (or other values are used)
      ! Edges using initial values (zero, above) are commented out
      !-----------------------------------------------------------------

      icells = 0
      if (iblock == 1) then              ! west edge
            do j = 1, ny_block
            do i = 1, ilo
               if (tmask(i,j)) then
!               icells = icells + 1
!               indxi(icells) = i
!               indxj(icells) = j
               endif
            enddo
            enddo
      endif

      if (iblock == nblocks_x) then      ! east edge
            ! locate ghost cell column (avoid padding)
            ibc = nx_block
            do i = nx_block, 1, -1
               npad = 0
               if (iglob(i) == 0) then
                  do j = 1, ny_block
                     npad = npad + jglob(j)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do j = 1, ny_block
            do i = ihi, ibc
               if (tmask(i,j)) then
               icells = icells + 1
               indxi(icells) = i
               indxj(icells) = j
               endif
            enddo
            enddo
      endif

      if (jblock == 1) then              ! south edge
            do j = 1, jlo
            do i = 1, nx_block
               if (tmask(i,j)) then
!               icells = icells + 1
!               indxi(icells) = i
!               indxj(icells) = j
               endif
            enddo
            enddo
      endif

      if (jblock == nblocks_y) then      ! north edge
            ! locate ghost cell row (avoid padding)
            ibc = ny_block
            do j = ny_block, 1, -1
               npad = 0
               if (jglob(j) == 0) then
                  do i = 1, nx_block
                     npad = npad + iglob(i)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do j = jhi, ibc
            do i = 1, nx_block
               if (tmask(i,j)) then
!               icells = icells + 1
!               indxi(icells) = i
!               indxj(icells) = j
               endif
            enddo
            enddo
      endif

      !-----------------------------------------------------------------
      ! Set restoring variables
      !-----------------------------------------------------------------

         do n = 1, ncat

            ! ice volume, snow volume
!DIR$ CONCURRENT !Cray
!cdir nodep      !NEC
!ocl novrec      !Fujitsu
            do ij = 1, icells
               i = indxi(ij)
               j = indxj(ij)

               aicen(i,j,n) = ainit(n)
               vicen(i,j,n) = hinit(n) * ainit(n) ! m
               vsnon(i,j,n) = min(aicen(i,j,n)*hsno_init,p2*vicen(i,j,n))
            enddo               ! ij

               ! surface temperature
               do ij = 1, icells
                  i = indxi(ij)
                  j = indxj(ij)
                  trcrn(i,j,nt_Tsfc,n) = min(Tsmelt, Tair(i,j) - Tffresh) !deg C
               enddo

               ! ice enthalpy, salinity 
               do k = 1, nilyr
                  do ij = 1, icells
                     i = indxi(ij)
                     j = indxj(ij)

                     ! assume linear temp profile and compute enthalpy
                     slope = Tf(i,j) - trcrn(i,j,nt_Tsfc,n)
                     Ti = trcrn(i,j,nt_Tsfc,n) &
                        + slope*(real(k,kind=dbl_kind)-p5) &
                                /real(nilyr,kind=dbl_kind)

                     if (ktherm == 2) then
                        ! enthalpy
                        trcrn(i,j,nt_qice+k-1,n) = &
                             enthalpy_mush(Ti, salinz(i,j,k))
                     else
                        trcrn(i,j,nt_qice+k-1,n) = &
                            -(rhoi * (cp_ice*(Tmltz(i,j,k)-Ti) &
                            + Lfresh*(c1-Tmltz(i,j,k)/Ti) - cp_ocn*Tmltz(i,j,k)))
                     endif

                     ! salinity
                     trcrn(i,j,nt_sice+k-1,n) = salinz(i,j,k)
                  enddo            ! ij
               enddo               ! nilyr

               ! snow enthalpy
               do k = 1, nslyr
                  do ij = 1, icells
                     i = indxi(ij)
                     j = indxj(ij)
                     Ti = min(c0, trcrn(i,j,nt_Tsfc,n))
                     trcrn(i,j,nt_qsno+k-1,n) = -rhos*(Lfresh - cp_ice*Ti)
                     
                  enddo            ! ij
               enddo               ! nslyr

         enddo                  ! ncat

   end subroutine set_restore_var

!=======================================================================

! initialize restoring variables using values from external file
! this routine assumes boundaries are not cyclic
! Modified from set_restore_var 2019/1/9

    subroutine set_restore_var_file (nx_block, ny_block, &
                                ilo, ihi, jlo, jhi, &
                                iglob,    jglob,    &
                                iblock,   jblock,   &
                                Tair,     sst,      &
                                Tf,                 &
                                salinz,   Tmltz,    &
!                                tmask,    aicen,    &
!! Added aice_ext & vicer 2019/1/9
!! Changed vicer to hice_ext 2019/2/14
                                tmask,    aice_ext, &
                                hice_ext, aicen,    &
                                trcrn,    ntrcr,    &
                                vicen,    vsnon)

! authors: E. C. Hunke, LANL

      use ice_blocks, only: nblocks_x, nblocks_y
      use ice_constants, only: c0, c1, c2, p2, p5, rhoi, rhos, Lfresh, &
           cp_ice, cp_ocn, Tsmelt, Tffresh, puny
      use ice_domain_size, only: nilyr, nslyr, ncat
      use ice_state, only: nt_Tsfc, nt_qice, nt_qsno, nt_sice, nt_fbri, tr_brine
      use ice_itd, only: hin_max, hi_min
      use ice_therm_mushy, only: enthalpy_mush
      use ice_therm_shared, only: ktherm
!! Added min_salin 2019/1/28
      use ice_zbgc_shared, only: min_salin
!! Added saltmax 2019/1/29
      use ice_therm_vertical, only: saltmax

      integer (kind=int_kind), intent(in) :: &
         nx_block, ny_block, & ! block dimensions
         ilo, ihi          , & ! physical domain indices
         jlo, jhi          , & !
         iglob(nx_block)   , & ! global indices
         jglob(ny_block)   , & !
         iblock            , & ! block indices
         jblock            , & !
         ntrcr                 ! number of tracers in use

      real (kind=dbl_kind), dimension (nx_block,ny_block), intent(in) :: &
         Tair    , & ! air temperature  (K)
         Tf      , & ! freezing temperature (C) 
         sst         ! sea surface temperature (C) ! currently not used

      real (kind=dbl_kind), dimension (nx_block,ny_block,nilyr), &
         intent(in) :: &
         salinz  , & ! initial salinity profile
         Tmltz       ! initial melting temperature profile

      logical (kind=log_kind), dimension (nx_block,ny_block), &
         intent(in) :: &
         tmask      ! true for ice/ocean cells

      real (kind=dbl_kind), dimension (nx_block,ny_block,ncat), &
         intent(out) :: &
         aicen , & ! concentration of ice
         vicen , & ! volume per unit area of ice          (m)
         vsnon     ! volume per unit area of snow         (m)

      real (kind=dbl_kind), dimension (nx_block,ny_block,ntrcr,ncat), &
         intent(out) :: &
         trcrn     ! ice tracers
                   ! 1: surface temperature of ice/snow (C)

!! Added aice_ext & vicer 2019/1/9
!! Changed vicer to hice_ext 2019/2/14
      real (kind=dbl_kind), dimension (nx_block,ny_block), &
         intent(in) :: &
         aice_ext,  & ! concentration of ice (all categories)
         hice_ext     ! thickness of ice (all categories)

      ! local variables

      integer (kind=int_kind) :: &
         i, j        , & ! horizontal indices
         ij          , & ! horizontal index, combines i and j loops
         ibc         , & ! ghost cell column or row
         npad        , & ! padding column/row counter
         k           , & ! ice layer index
         n           , & ! thickness category index
         it          , & ! tracer index
         icells          ! number of cells initialized with ice

      integer (kind=int_kind), dimension(nx_block*ny_block) :: &
         indxi, indxj    ! compressed indices for cells with restoring

      real (kind=dbl_kind) :: &
         slope, Ti, sum, hbar, &
         ainit(ncat), &  ! initial ice concentration
         hinit(ncat), &  ! initial ice thickness
!! Changed ainit & hinit dimensions 2019/1/9
!         ainit(nx_block,ny_block,ncat), &  ! initial ice concentration
!         hinit(nx_block,ny_block,ncat), &  ! initial ice thickness

         hsno_init       ! initial snow thickness

!! Added salinz1 2019/1/28
      real (kind=dbl_kind) :: salinz1

      salinz1=saltmax

      indxi(:) = 0
      indxj(:) = 0

      !-----------------------------------------------------------------
      ! Initialize restoring variables everywhere on grid
      !-----------------------------------------------------------------

      do n = 1, ncat
         do j = 1, ny_block
         do i = 1, nx_block
            aicen(i,j,n) = c0
            vicen(i,j,n) = c0
            vsnon(i,j,n) = c0
            trcrn(i,j,nt_Tsfc,n) = Tf(i,j)  ! surface temperature 
            if (ntrcr >= 2) then
               do it = 2, ntrcr
                  trcrn(i,j,it,n) = c0
               enddo
            endif
            if (tr_brine) trcrn(i,j,nt_fbri,n) = c1
         enddo
         enddo
      enddo

      !-----------------------------------------------------------------
      ! initial area and thickness in ice-occupied restoring cells
      !-----------------------------------------------------------------

      hsno_init = 0.20_dbl_kind ! initial snow thickness (m)

      do n = 1, ncat
         if (n < ncat) then
            hinit(n) = p5*(hin_max(n-1) + hin_max(n)) ! m
         else                ! n=ncat
            hinit(n) = (hin_max(n-1) + c1) ! m
         endif
      enddo ! n

      icells = 0
      do j = jlo, jhi
         do i = ilo, ihi
            if (tmask(i,j)) then
               ! place ice in high latitudes where ocean sfc is cold
               if (aice_ext(i,j) > puny) then
                  icells = icells + 1
                  indxi(icells) = i
                  indxj(icells) = j
               endif            ! cold surface
            endif               ! tmask
         enddo                  ! i
      enddo                     ! j

      do ij = 1, icells
         i = indxi(ij)
         j = indxj(ij)

         ! thickness of the ice-covered part of the cell; hice_ext itself
         ! is not modified, since this routine is called every time step
         hbar = hice_ext(i,j)/aice_ext(i,j)
         sum = c0
         do n = 1, ncat
            ! parabola, max at h=hbar, zero at h=0, 2*hbar
            ainit(n) = max(c0, (c2*hbar*hinit(n) - hinit(n)**2))
            sum = sum + ainit(n)
         enddo
         do n = 1, ncat
            ainit(n) = ainit(n) / (sum + puny/ncat) * aice_ext(i,j)
         enddo

         do n = 1, ncat

            aicen(i,j,n) = ainit(n)

            vicen(i,j,n) = hinit(n) * ainit(n) ! m
            vsnon(i,j,n) = min(aicen(i,j,n)*hsno_init,p2*vicen(i,j,n))
            if (tr_brine) trcrn(i,j,nt_fbri,n) = c1
         enddo               ! ncat
      enddo               ! ij

      !-----------------------------------------------------------------
      ! Define cells where ice is placed (or other values are used)
      ! Edges using initial values (zero, above) are commented out
      !-----------------------------------------------------------------

      icells = 0
      if (iblock == 1) then              ! west edge
            do j = 1, ny_block
            do i = 1, ilo
               if (tmask(i,j)) then
                 icells = icells + 1
                 indxi(icells) = i
                 indxj(icells) = j
               endif
            enddo
            enddo
      endif

      if (iblock == nblocks_x) then      ! east edge
            ! locate ghost cell column (avoid padding)
            ibc = nx_block
            do i = nx_block, 1, -1
               npad = 0
               if (iglob(i) == 0) then
                  do j = 1, ny_block
                     npad = npad + jglob(j)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do j = 1, ny_block
            do i = ihi, ibc
               if (tmask(i,j)) then
                 icells = icells + 1
                 indxi(icells) = i
                 indxj(icells) = j
               endif
            enddo
            enddo
      endif

      if (jblock == 1) then              ! south edge
            do j = 1, jlo
            do i = 1, nx_block
               if (tmask(i,j)) then
                  icells = icells + 1
                  indxi(icells) = i
                  indxj(icells) = j
               endif
            enddo
            enddo
      endif

      if (jblock == nblocks_y) then      ! north edge
            ! locate ghost cell row (avoid padding)
            ibc = ny_block
            do j = ny_block, 1, -1
               npad = 0
               if (jglob(j) == 0) then
                  do i = 1, nx_block
                     npad = npad + iglob(i)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo
            do j = jhi, ibc
            do i = 1, nx_block
               if (tmask(i,j)) then
                 icells = icells + 1
                 indxi(icells) = i
                 indxj(icells) = j
               endif
            enddo
            enddo
      endif

      !-----------------------------------------------------------------
      ! Set restoring variables
      !-----------------------------------------------------------------
         do n = 1, ncat

!DIR$ CONCURRENT !Cray
!cdir nodep      !NEC
!ocl novrec      !Fujitsu


               ! surface temperature
               do ij = 1, icells
                  i = indxi(ij)
                  j = indxj(ij)
                  trcrn(i,j,nt_Tsfc,n) = min(Tsmelt, Tair(i,j) - Tffresh) !deg C
               enddo

               ! ice enthalpy, salinity 
               do k = 1, nilyr
                  do ij = 1, icells
                     i = indxi(ij)
                     j = indxj(ij)

                     ! assume linear temp profile and compute enthalpy
                     slope = Tf(i,j) - trcrn(i,j,nt_Tsfc,n)
                     Ti = trcrn(i,j,nt_Tsfc,n) &
                        + slope*(real(k,kind=dbl_kind)-p5) &
                                /real(nilyr,kind=dbl_kind)

                     if (ktherm == 2) then
                        ! enthalpy
                        trcrn(i,j,nt_qice+k-1,n) = &
                             enthalpy_mush(Ti, salinz(i,j,k))
                     else
                        trcrn(i,j,nt_qice+k-1,n) = &
                            -(rhoi * (cp_ice*(Tmltz(i,j,k)-Ti) &
                            + Lfresh*(c1-Tmltz(i,j,k)/Ti) - cp_ocn*Tmltz(i,j,k)))
                     endif

                     ! salinity
                     trcrn(i,j,nt_sice+k-1,n) = salinz(i,j,k)
                  enddo            ! ij
               enddo               ! nilyr

               ! snow enthalpy
               do k = 1, nslyr
                  do ij = 1, icells
                     i = indxi(ij)
                     j = indxj(ij)
                     Ti = min(c0, trcrn(i,j,nt_Tsfc,n))
                     trcrn(i,j,nt_qsno+k-1,n) = -rhos*(Lfresh - cp_ice*Ti)
                     
                  enddo            ! ij
               enddo               ! nslyr

         enddo                  ! ncat

   end subroutine set_restore_var_file


!=======================================================================

!  This subroutine is intended for restoring the ice state to desired
!  values in cells surrounding the grid.
!  Note: This routine will need to be modified for nghost > 1.
!        We assume padding occurs only on east and north edges.

 subroutine ice_HaloRestore

      use ice_blocks, only: block, get_block, nblocks_x, nblocks_y
      use ice_calendar, only: dt
      use ice_constants, only: c0, secday
      use ice_domain, only: ew_boundary_type, ns_boundary_type, &
          nblocks, blocks_ice
!! Added tmask, t2ugrid_vector, u2tgrid_vector 2018/12/20
      use ice_grid, only: tmask, umask, t2ugrid_vector, u2tgrid_vector
!! Added ice_flux and ice_state 2019/1/11
!! Changed vicer to hice_ext 2019/2/14
      use ice_flux, only: sst, Tf, Tair, salinz, Tmltz, &
                          uocn, vocn
      use ice_state, only: aice_ext, hice_ext, uvel_ext, vvel_ext

!-----------------------------------------------------------------------
!
!  local variables
!
!-----------------------------------------------------------------------

   integer (int_kind) :: &
     i,j,iblk,nt,n,      &! dummy loop indices
     ilo,ihi,jlo,jhi,    &! beginning and end of physical domain
     ibc,                &! ghost cell column or row
!     npad                 ! padding column/row counter
     npad,               &! padding column/row counter
!! Copied from ice_HaloRestore_init 2019/1/10
     iglob(nx_block),    &! global indices
     jglob(ny_block),    &! global indices
     iblock, jblock       ! block indices

   type (block) :: &
     this_block  ! block info for current block

   real (dbl_kind) :: &
     ctime                ! dt/trest

   logical (log_kind) :: &
     linflow              ! ice is moving into the domain

   call ice_timer_start(timer_bound)

!-----------------------------------------------------------------------
!
!  Initialize
!
!-----------------------------------------------------------------------

      ! for now, use same restoring constant as for SST
      if (trestore == 0) then
         trest = dt          ! use data instantaneously
      else
         trest = real(trestore,kind=dbl_kind) * secday ! seconds
      endif
      ctime = dt/trest

      if (trim(restore_ic) == 'file') then
       ! restore to values from external file 
       !$OMP PARALLEL DO PRIVATE(iblk,ilo,ihi,jlo,jhi,this_block, &
       !$OMP                     iglob,jglob,iblock,jblock)
       do iblk = 1, nblocks
          this_block = get_block(blocks_ice(iblk),iblk)         
          ilo = this_block%ilo
          ihi = this_block%ihi
          jlo = this_block%jlo
          jhi = this_block%jhi
          iglob = this_block%i_glob
          jglob = this_block%j_glob
          iblock = this_block%iblock
          jblock = this_block%jblock

          call set_restore_var_file (nx_block,       ny_block,           &
                               ilo, ihi,            jlo, jhi,            &
                               iglob,               jglob,               &
                               iblock,              jblock,              &
                               Tair (:,:,    iblk), sst  (:,:,    iblk), &
                               Tf   (:,:,    iblk),                      &
                               salinz(:,:,:, iblk), Tmltz(:,:,:,  iblk), &
                               tmask(:,:,    iblk),                      &
                               aice_ext(:,:,    iblk),                   &
                               hice_ext(:,:,    iblk),                   &
                               aicen_rest(:,:,  :,iblk),                 &
                               trcrn_rest(:,:,:,:,iblk), ntrcr,          &
                               vicen_rest(:,:,  :,iblk),                 &
                               vsnon_rest(:,:,  :,iblk))
       enddo ! iblk
       !$OMP END PARALLEL DO
      endif

!-----------------------------------------------------------------------
!
!  Restore values in cells surrounding the grid
!
!-----------------------------------------------------------------------

   !$OMP PARALLEL DO PRIVATE(iblk,ilo,ihi,jlo,jhi,this_block, &
   !$OMP                     i,j,n,nt,ibc,npad)
   do iblk = 1, nblocks
      this_block = get_block(blocks_ice(iblk),iblk)         
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi

      if (this_block%iblock == 1) then              ! west edge
         if (trim(ew_boundary_type) /= 'cyclic') then
            do n = 1, ncat
            do j = 1, ny_block
            do i = 1, ilo
              if (tmask(i,j,iblk)) then
                if (bdy_forced(1)) then
                  linflow = uvel_ext(i,j,iblk) > c0     ! external ice velocity is inward
                else
                  linflow = uvel(i,j,iblk) > c0 .or. &  ! ice velocity is inward
                            uocn(i,j,iblk) > c0       ! ocean current is inward
                endif
                if (linflow) then
                  aicen(i,j,n,iblk) = aicen(i,j,n,iblk) &
                     + (aicen_rest(i,j,n,iblk)-aicen(i,j,n,iblk))*ctime
                  vicen(i,j,n,iblk) = vicen(i,j,n,iblk) &
                     + (vicen_rest(i,j,n,iblk)-vicen(i,j,n,iblk))*ctime
                  vsnon(i,j,n,iblk) = vsnon(i,j,n,iblk) &
                     + (vsnon_rest(i,j,n,iblk)-vsnon(i,j,n,iblk))*ctime
                  do nt = 1, ntrcr
                     trcrn(i,j,nt,n,iblk) = trcrn(i,j,nt,n,iblk) &
                        + (trcrn_rest(i,j,nt,n,iblk)-trcrn(i,j,nt,n,iblk))*ctime
                  enddo
                endif
              endif
            enddo
            enddo
            enddo

            do j = 1, ny_block
              do i = 1, ilo
                if (umask(i,j,iblk) .and. .not. bdy_outflow(1)) then
                  uvel(i,j,iblk) = uvel(ilo+1,j,iblk)
                  vvel(i,j,iblk) = c0 ! make ice drift strictly normal to boundary
                  strength(i,j,iblk) = strength(ilo+1,j,iblk)
                endif
              enddo ! i
            enddo ! j

         endif
      endif

      if (this_block%iblock == nblocks_x) then  ! east edge
         if (trim(ew_boundary_type) /= 'cyclic') then
            ! locate ghost cell column (avoid padding)
            ibc = nx_block
            do i = nx_block, 1, -1
               npad = 0
               if (this_block%i_glob(i) == 0) then
                  do j = 1, ny_block
                     npad = npad + this_block%j_glob(j)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do n = 1, ncat
            do j = 1, ny_block
            do i = ihi, ibc
              if (tmask(i,j,iblk)) then
                if (bdy_forced(2)) then
                  linflow = uvel_ext(i,j,iblk) < c0     ! external ice velocity is inward
                else
                  linflow = uvel(i,j,iblk) < c0 .or. &  ! ice velocity is inward
                            uocn(i,j,iblk) < c0       ! ocean current is inward
                endif
                if (linflow) then
                  aicen(i,j,n,iblk) = aicen(i,j,n,iblk) &
                     + (aicen_rest(i,j,n,iblk)-aicen(i,j,n,iblk))*ctime
                  vicen(i,j,n,iblk) = vicen(i,j,n,iblk) &
                     + (vicen_rest(i,j,n,iblk)-vicen(i,j,n,iblk))*ctime
                  vsnon(i,j,n,iblk) = vsnon(i,j,n,iblk) &
                     + (vsnon_rest(i,j,n,iblk)-vsnon(i,j,n,iblk))*ctime
                  do nt = 1, ntrcr
                     trcrn(i,j,nt,n,iblk) = trcrn(i,j,nt,n,iblk) &
                        + (trcrn_rest(i,j,nt,n,iblk)-trcrn(i,j,nt,n,iblk))*ctime
                  enddo
                endif
              endif
            enddo
            enddo
            enddo

            do j = 1, ny_block
              do i = ihi, ibc
                if (umask(i,j,iblk) .and. .not. bdy_outflow(2)) then
                  uvel(i,j,iblk) = uvel(ihi-1,j,iblk)
                  vvel(i,j,iblk) = c0
                  strength(i,j,iblk) = strength(ihi-1,j,iblk)
                endif
              enddo ! i
            enddo ! j

         endif
      endif

      if (this_block%jblock == 1) then              ! south edge
         if (trim(ns_boundary_type) /= 'cyclic') then
            do n = 1, ncat
            do j = 1, jlo
            do i = 1, nx_block
              if (tmask(i,j,iblk)) then
                if (bdy_forced(3)) then
                  linflow = vvel_ext(i,j,iblk) > c0     ! external ice velocity is inward
                else
                  linflow = vvel(i,j,iblk) > c0 .or. &  ! ice velocity is inward
                            vocn(i,j,iblk) > c0       ! ocean current is inward
                endif
                if (linflow) then
                  aicen(i,j,n,iblk) = aicen(i,j,n,iblk) &
                     + (aicen_rest(i,j,n,iblk)-aicen(i,j,n,iblk))*ctime
                  vicen(i,j,n,iblk) = vicen(i,j,n,iblk) &
                     + (vicen_rest(i,j,n,iblk)-vicen(i,j,n,iblk))*ctime
                  vsnon(i,j,n,iblk) = vsnon(i,j,n,iblk) &
                     + (vsnon_rest(i,j,n,iblk)-vsnon(i,j,n,iblk))*ctime
                  do nt = 1, ntrcr
                     trcrn(i,j,nt,n,iblk) = trcrn(i,j,nt,n,iblk) &
                        + (trcrn_rest(i,j,nt,n,iblk)-trcrn(i,j,nt,n,iblk))*ctime
                  enddo
                endif
              endif
            enddo
            enddo
            enddo

            do j = 1, jlo
              do i = 1, nx_block
                if (umask(i,j,iblk) .and. .not. bdy_outflow(3)) then
                  uvel(i,j,iblk) = c0
                  vvel(i,j,iblk) = vvel(i,jlo+1,iblk)
                  strength(i,j,iblk) = strength(i,jlo+1,iblk)
                endif
              enddo ! i
            enddo ! j

         endif
      endif

      if (this_block%jblock == nblocks_y) then  ! north edge
         if (trim(ns_boundary_type) /= 'cyclic' .and. &
             trim(ns_boundary_type) /= 'tripole' .and. &
             trim(ns_boundary_type) /= 'tripoleT') then
            ! locate ghost cell row (avoid padding)
            ibc = ny_block
            do j = ny_block, 1, -1
               npad = 0
               if (this_block%j_glob(j) == 0) then
                  do i = 1, nx_block
                     npad = npad + this_block%i_glob(i)
                  enddo
               endif
               if (npad /= 0) ibc = ibc - 1
            enddo

            do n = 1, ncat
            do j = jhi, ibc
            do i = 1, nx_block
              if (tmask(i,j,iblk)) then
                if (bdy_forced(4)) then
                  linflow = vvel_ext(i,j,iblk) < c0     ! external ice velocity is inward
                else
                  linflow = vvel(i,j,iblk) < c0 .or. &  ! ice velocity is inward
                            vocn(i,j,iblk) < c0       ! ocean current is inward
                endif
                if (linflow) then
                  aicen(i,j,n,iblk) = aicen(i,j,n,iblk) &
                     + (aicen_rest(i,j,n,iblk)-aicen(i,j,n,iblk))*ctime
                  vicen(i,j,n,iblk) = vicen(i,j,n,iblk) &
                     + (vicen_rest(i,j,n,iblk)-vicen(i,j,n,iblk))*ctime
                  vsnon(i,j,n,iblk) = vsnon(i,j,n,iblk) &
                     + (vsnon_rest(i,j,n,iblk)-vsnon(i,j,n,iblk))*ctime
                  do nt = 1, ntrcr
                     trcrn(i,j,nt,n,iblk) = trcrn(i,j,nt,n,iblk) &
                        + (trcrn_rest(i,j,nt,n,iblk)-trcrn(i,j,nt,n,iblk))*ctime
                  enddo
                endif
              endif
            enddo
            enddo
            enddo

            do j = jhi, ibc
              do i = 1, nx_block
                if (umask(i,j,iblk) .and. .not. bdy_outflow(4)) then
                  uvel(i,j,iblk) = c0
                  vvel(i,j,iblk) = vvel(i,jhi-1,iblk)
                  strength(i,j,iblk) = strength(i,jhi-1,iblk)
                endif
              enddo ! i
            enddo ! j

         endif
      endif

   enddo ! iblk
   !$OMP END PARALLEL DO

   call bound_state (aicen, trcrn, vicen, vsnon)

   ! aggregate after the halo update, so that the aggregated fields in the
   ! halo cells are consistent with the neighboring blocks
   !$OMP PARALLEL DO PRIVATE(iblk)
   do iblk = 1, nblocks
      call aggregate (nx_block,          ny_block,             &
                      aicen(:,:,:,iblk),                       &
                      trcrn(:,:,1:ntrcr,:,iblk),               &
                      vicen(:,:,:,iblk), vsnon(:,:,  :,iblk),  &
                      aice (:,:,  iblk),                       &
                      trcr (:,:,1:ntrcr,  iblk),               &
                      vice (:,:,  iblk), vsno (:,:,    iblk),  &
                      aice0(:,:,  iblk), tmask(:,:,    iblk),  &
                      ntrcr, trcr_depend(1:ntrcr)) 
   enddo ! iblk
   !$OMP END PARALLEL DO

   call ice_timer_stop(timer_bound)

 end subroutine ice_HaloRestore

!=======================================================================

!  Set the boundary flags from the namelist boundary types.

 subroutine ice_bdy_init

      use ice_constants, only: c0
      use ice_exit, only: abort_ice
      use ice_state, only: uvel_ext, vvel_ext

   character (len=char_len) :: &
     bdy_type(4)          ! boundary types (west, east, south, north)

   integer (int_kind) :: &
     n                    ! boundary index

   bdy_type = (/ ice_bdy_west, ice_bdy_east, ice_bdy_south, ice_bdy_north /)

   do n = 1, 4
      if (open_bdy_outflow .and. trim(bdy_type(n)) == 'closed') &
         bdy_type(n) = 'open'
      select case (trim(bdy_type(n)))
      case ('closed')
         bdy_outflow(n) = .false.
         bdy_forced (n) = .false.
      case ('open')
         bdy_outflow(n) = .true.
         bdy_forced (n) = .false.
      case ('forced')
         bdy_outflow(n) = .true.
         bdy_forced (n) = .true.
      case default
         call abort_ice('ice_bdy_init: ice_bdy_west/east/south/north '// &
                        'must be closed, open or forced')
      end select
   enddo

   ice_bdy_west  = bdy_type(1)
   ice_bdy_east  = bdy_type(2)
   ice_bdy_south = bdy_type(3)
   ice_bdy_north = bdy_type(4)

   if (any(bdy_forced) .and. .not. restore_ice) &
      call abort_ice('ice_bdy_init: forced ice boundaries require '// &
                     'restore_ice = .true.')

   uvel_ext(:,:,:) = c0
   vvel_ext(:,:,:) = c0

 end subroutine ice_bdy_init

!=======================================================================

!  Set the ice velocity on open and forced domain boundaries.
!  The velocity points on the outer edge of the domain lie in the halo
!  (west and south edges) or are masked as land because they touch a
!  ghost cell (east and north edges), so the dynamics leave them at zero
!  and no ice can cross the boundary.
!  - forced boundaries: where the external data have ice (aice_ext > puny)
!    in an adjacent edge cell, and no adjacent edge cell touches land (see
!    init_bdy_fmask), the velocity at the inner corners of the
!    edge row (first row of physical cells) is set to the external ice
!    velocity uvel_ext/vvel_ext if that is directed into the domain. If it
!    is directed out of the domain, the normal velocity is the more outward
!    of the model and external velocities, so that the forcing never slows
!    down outflowing ice (which would make it pile up at the boundary).
!    Elsewhere the model velocity is kept.
!  - open and forced boundaries: the normal velocity on the boundary is
!    copied from the adjacent inner corner where it is directed out of
!    the domain. Inward velocities and the tangential component are set
!    to zero (the ghost cells hold no ice); ice enters through
!    ice_HaloRestore, which restores the edge row on inflow.
!  Call after the dynamics and before the transport.
!  Note: This routine assumes nghost = 1.

 subroutine ice_bdy_velocity

      use ice_blocks, only: block, get_block, nblocks_x, nblocks_y
      use ice_constants, only: c0, p5, puny
      use ice_domain, only: nblocks, blocks_ice
      use ice_state, only: aice_ext, uvel_ext, vvel_ext

   integer (int_kind) :: &
     i,j,iblk,           &! dummy loop indices
     ip,jp,              &! i+1, j+1 limited to the block
     ilo,ihi,jlo,jhi      ! beginning and end of physical domain

   logical (log_kind) :: &
     lforce               ! prescribe the external velocity

   type (block) :: &
     this_block  ! block info for current block

   if (.not. any(bdy_outflow)) return

   if (any(bdy_forced) .and. .not. allocated(fmask_x)) call init_bdy_fmask

   call ice_timer_start(timer_bound)

   !$OMP PARALLEL DO PRIVATE(iblk,ilo,ihi,jlo,jhi,this_block,i,j,ip,jp,lforce)
   do iblk = 1, nblocks
      this_block = get_block(blocks_ice(iblk),iblk)
         ilo = this_block%ilo
         ihi = this_block%ihi
         jlo = this_block%jlo
         jhi = this_block%jhi

      ! The loops include the halo rows/columns of the block, which hold
      ! valid velocities from the neighboring blocks after the dynamics.

      if (this_block%iblock == 1 .and. bdy_outflow(1)) then         ! west edge
         do j = 1, ny_block
            jp = min(j+1, ny_block)
            lforce = bdy_forced(1) .and. fmask_y(ilo,j,iblk) > p5 .and. &
                     max(aice_ext(ilo,j,iblk), aice_ext(ilo,jp,iblk)) > puny
            if (lforce) then
               if (uvel_ext(ilo,j,iblk) > c0) then   ! inflow
                  uvel(ilo,j,iblk) = uvel_ext(ilo,j,iblk)
                  vvel(ilo,j,iblk) = vvel_ext(ilo,j,iblk)
               else                                ! outflow
                  uvel(ilo,j,iblk) = min(uvel(ilo,j,iblk), uvel_ext(ilo,j,iblk))
               endif
            endif
            uvel(ilo-1,j,iblk) = min(uvel(ilo,j,iblk), c0)
            vvel(ilo-1,j,iblk) = c0
         enddo
      endif

      if (this_block%iblock == nblocks_x .and. bdy_outflow(2)) then ! east edge
         do j = 1, ny_block
            jp = min(j+1, ny_block)
            lforce = bdy_forced(2) .and. fmask_y(ihi-1,j,iblk) > p5 .and. &
                     max(aice_ext(ihi,j,iblk), aice_ext(ihi,jp,iblk)) > puny
            if (lforce) then
               if (uvel_ext(ihi-1,j,iblk) < c0) then   ! inflow
                  uvel(ihi-1,j,iblk) = uvel_ext(ihi-1,j,iblk)
                  vvel(ihi-1,j,iblk) = vvel_ext(ihi-1,j,iblk)
               else                                ! outflow
                  uvel(ihi-1,j,iblk) = max(uvel(ihi-1,j,iblk), uvel_ext(ihi-1,j,iblk))
               endif
            endif
            uvel(ihi,j,iblk) = max(uvel(ihi-1,j,iblk), c0)
            vvel(ihi,j,iblk) = c0
         enddo
      endif

      if (this_block%jblock == 1 .and. bdy_outflow(3)) then         ! south edge
         do i = 1, nx_block
            ip = min(i+1, nx_block)
            lforce = bdy_forced(3) .and. fmask_x(i,jlo,iblk) > p5 .and. &
                     max(aice_ext(i,jlo,iblk), aice_ext(ip,jlo,iblk)) > puny
            if (lforce) then
               if (vvel_ext(i,jlo,iblk) > c0) then   ! inflow
                  uvel(i,jlo,iblk) = uvel_ext(i,jlo,iblk)
                  vvel(i,jlo,iblk) = vvel_ext(i,jlo,iblk)
               else                                ! outflow
                  vvel(i,jlo,iblk) = min(vvel(i,jlo,iblk), vvel_ext(i,jlo,iblk))
               endif
            endif
            uvel(i,jlo-1,iblk) = c0
            vvel(i,jlo-1,iblk) = min(vvel(i,jlo,iblk), c0)
         enddo
      endif

      if (this_block%jblock == nblocks_y .and. bdy_outflow(4)) then ! north edge
         do i = 1, nx_block
            ip = min(i+1, nx_block)
            lforce = bdy_forced(4) .and. fmask_x(i,jhi-1,iblk) > p5 .and. &
                     max(aice_ext(i,jhi,iblk), aice_ext(ip,jhi,iblk)) > puny
            if (lforce) then
               if (vvel_ext(i,jhi-1,iblk) < c0) then   ! inflow
                  uvel(i,jhi-1,iblk) = uvel_ext(i,jhi-1,iblk)
                  vvel(i,jhi-1,iblk) = vvel_ext(i,jhi-1,iblk)
               else                                ! outflow
                  vvel(i,jhi-1,iblk) = max(vvel(i,jhi-1,iblk), vvel_ext(i,jhi-1,iblk))
               endif
            endif
            uvel(i,jhi,iblk) = c0
            vvel(i,jhi,iblk) = max(vvel(i,jhi-1,iblk), c0)
         enddo
      endif

   enddo ! iblk
   !$OMP END PARALLEL DO

   call ice_timer_stop(timer_bound)

 end subroutine ice_bdy_velocity

!=======================================================================

!  Set the corner masks fmask_x and fmask_y for forced boundaries.
!  The external ice velocity is prescribed only at corners where the
!  corner and its two neighbours along the boundary are ocean (umask).
!  Next to a coastline the model velocity goes to zero at the land
!  corners; prescribing the external velocity at a corner beside them
!  makes the velocity field inconsistent there, and the transport can
!  then move open water out of fully ice-covered edge cells (negative
!  area). Such corners keep the model velocity, as on open boundaries.

 subroutine init_bdy_fmask

      use ice_blocks, only: block, get_block
      use ice_boundary, only: ice_HaloUpdate
      use ice_constants, only: c0, c1, field_loc_NEcorner, field_type_scalar
      use ice_domain, only: nblocks, blocks_ice, halo_info
      use ice_grid, only: umask

   integer (int_kind) :: &
     i,j,iblk,           &! dummy loop indices
     ilo,ihi,jlo,jhi      ! beginning and end of physical domain

   type (block) :: &
     this_block  ! block info for current block

   allocate (fmask_x(nx_block,ny_block,max_blocks), &
             fmask_y(nx_block,ny_block,max_blocks))
   fmask_x(:,:,:) = c0
   fmask_y(:,:,:) = c0

   do iblk = 1, nblocks
      this_block = get_block(blocks_ice(iblk),iblk)
      ilo = this_block%ilo
      ihi = this_block%ihi
      jlo = this_block%jlo
      jhi = this_block%jhi
      do j = jlo, jhi
      do i = ilo, ihi
         if (umask(i-1,j,iblk) .and. umask(i,j,iblk) .and. umask(i+1,j,iblk)) &
            fmask_x(i,j,iblk) = c1
         if (umask(i,j-1,iblk) .and. umask(i,j,iblk) .and. umask(i,j+1,iblk)) &
            fmask_y(i,j,iblk) = c1
      enddo
      enddo
   enddo

   call ice_HaloUpdate (fmask_x, halo_info, field_loc_NEcorner, field_type_scalar)
   call ice_HaloUpdate (fmask_y, halo_info, field_loc_NEcorner, field_type_scalar)

 end subroutine init_bdy_fmask

!=======================================================================

      end module ice_restoring

!=======================================================================
