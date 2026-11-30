! $Id$

#include "MAPL.h"

!=============================================================================

module GEOS_PChemGridCompMod

   !BOP

   ! !MODULE: GEOS_PChemGridCompMod

   ! !DESCRIPTION:
   !   {\tt GEOS\_PChem} is a proxy component for Aerochem that implements the
   !    specification or simple parameterization of the Aerochem species. It works
   !    on three types of species: chemical species (oxygen, nitrous oxide, CFC-11,
   !    CFC-12, CFC-22, methane, water vapor), diagnostic species (age-of-air),
   !    and aerosols (arbitrary).
   !
   !    Each of the chemical species can be treated in one
   !    of two ways: parameterized prediction from tabled zonally-symmetric production and
   !    loss (P-L) data, or specifycation from zonally-symmetric values (see Resources section
   !    for how to control thios behavior).  A single flat file containing
   !    both the P-L and climatology data {\it must} be provided (see Resources section).
   !    Aerosols are set to 3-dimensional climatological values.
   !    The ``age-of-air'' is predicted by setting the surface values of this tracer
   !    to the to zero and advancing other levels by dt.
   !    All of these quantities except water vapor are INTERNAL state variables of
   !    {\tt GEOS\_PChem}. Water vapor is assumed to be a Friendly Import and {\tt GEOS\_PChem}
   !    leaves it unmodified below the tropopause, or the 200 hPa level if the tropopause
   !    is below this level.
   !
   !
   !    For chemical species, the production rate is tabled directly.
   !    For the loss, a rate coefficient is tabled.  Using Odd-oxygen $O_x$ as an example,
   !    the species are updated as follows:
   !    $$
   !    \frac{\partial O_x}{\partial t} =
   !        \dot{Q}_{o} - \kappa_{o} O_x
   !    $$
   !    where $O_x$ is the specific mass of odd oxygen, $ \dot{Q}_{o}$ is the
   !    odd oxygen production rate, $\kappa_{o}$ is the tabled rate
   !    coefficient for odd oxygen loss. This is finite differenced in time as:
   !    $$
   !      O_x^{n+1} =  \frac{O_x^{n} + \Delta t \dot{Q}_{o} }{1 + \Delta t \kappa_{o}}
   !    $$
   !
   !    The component reads the monthly tables of the zonally averaged climatology of concentration
   !    and production rates and loss frequencies in intialize. These are saved in the private
   !    internal state, which is static. The climatologies are interpolated to the natural
   !    locations and updated in the run method, and are kept in INTERNAL, an ESMF state attached to the
   !    GEOS GENERIC object in the component. If no restart is specified for the
   !    INTERNAL, the species are initialized to zero.
   !
   !    We have added a generalization that allows for a multiple-year climatology. Add
   !     pchem\_clim\_years: nnn
   !     pchem\_clim: dsn
   !    to the AGCM.tmpl, where nnn is the number of years in the climatology and dsn is
   !    the data set name.  We do not allow use of the production and loss parameterization when
   !    pchem\_clim\_years is greater than one.
   !
   !    Ozone is diagnosed from $O_x$ by assuming that it accounts for all
   !    $O_x$ at pressures greater than 100 Pa (1 hPa) during the day and at all
   !    pressures at night. For those daylit cells where pressures are less than 1 hPa,
   !    we assume that the ozone fraction in $O_x$ decreases exponentially with decreasing
   !    pressure.
   !
   !    Aerosols are read from 3-dimensional data files that have to be on model levels
   !    but may be on any regular lat-lon grid. These are hdf files and horizontal
   !    interpolation is done through CFIO. The aerosols are read into a bundle that
   !    is exported, and the number and names of the aerosols in the bundle are set
   !    from the CFIO file.
   !\newline
   !
   !
   !    \textbf{PC: ProTeX can parse the list of resources directly from the source code, if the
   !    MAPL\_GetResouce calls are enclosed within the !BOR/!EOR. See, for example,}
   !    `\textit{RESOURCES:}' \textbf{below.}\\\\
   !
   !
   !
   !  !RESOURCES:
   !     >> RUN\_DT:  none    real    seconds
   !        Heartbeat. {\tt GEOS\_PChem} is called all the time.
   !     >> pchem\_clim:                'pchem\_clim.dat'  string    none
   !           Zonally-symmetric chemistry data flat file.
   !     >> {\it{name}}\_FIXED\_VALUE:    use\_file          real      pppv
   !           Constant value at which to fix chemical species {\it{name}}.  If not specified,
   !         the file data will be used. If specified, {\it{name}}\_RELAXTIME: is ignored.
   !          {\it{name}} can be any of OX, CH4, N2O, CFC11, CFC12, HCFC22.
   !     >> {\it{name}}\_RELAXTIME:       0.0                real       seconds
   !         Timescale of relaxation to climatology on file for chemical species {\it{name}}.
   !         For values $<= 0$, the P-L parameterization will be used. To hold at the file's
   !         zonally-symmetric climatology, use a small positive number.
   !         {\it{name}} can be any of OX, CH4, N2O, CFC11, CFC12, HCFC22, H2O.
   !     >> {\it{name}}\_PCRIT:          1.e+16             real      Pa
   !           Pressure of level above which the relaxation to climatology is done. This is
   !         ignored if {\it{name}}\_RELAXTIME: is ignored or if {\it{name}}\_RELAXTIME: is $<= 0$.
   !         {\it{name}} can be any of OX, CH4, N2O, CFC11, CFC12, HCFC22.
   !     >> {\it{name}}\_DELP:           1.e-16             real      Pa
   !           Pressure interval over which the relaxation to climatology is ramped-in. This is
   !         ignored if {\it{name}}\_RELAXTIME: is ignored or if {\it{name}}\_RELAXTIME: is $<= 0$
   !         {\it{name}} can be any of OX, CH4, N2O, CFC11, CFC12, HCFC22.
   !     >> {\it{name}}\_SERVICES:       []                 list      none
   !           Services this species subscribes to, any of TRADV, TRDIFF, MTR, TRANA
   !         (MAPL2: {\it{name}}\_FRIENDLIES, component names DYNAMICS, TURBULENCE, MOIST,
   !         ANALYSIS). {\it{name}} can be any of OX, CH4, N2O, CFC11, CFC12, HCFC22, AOA.
   !
   ! !USES:

   use ESMF
   use MAPL
   use mapl_TimeInterpolation_mod, only: MAPL_ClimInterpFac ! not re-exported by MAPL
   use gFTL2_StringVector, only: StringVector
   use Chem_RegistryMod
   use netcdf

   implicit none
   private
#include "mpif.h"

   ! !PUBLIC MEMBER FUNCTIONS:

   public SetServices

   !EOP

   !=============================================================================

   type T_Pchem_STATE
      private
      integer :: NLATS, NLEVS
      real, pointer, dimension(:) :: LATS => null()
      real, pointer, dimension(:) :: LEVS => null()
      real, pointer, dimension(:, :, :, :, :) :: MNPL => null() ! Production rates and loss frequencies
      real, pointer, dimension(:, :, :, :) :: MNCV => null() ! Concentration (mole fraction)

      real, pointer, dimension(:, :, :) :: H2OprRate => null() ! H2O production rate
      real, pointer, dimension(:, :, :) :: H2OlsRate => null() ! H2O loss rate

      integer :: OX = 1
      integer :: N2O = 2
      integer :: CFC11 = 3
      integer :: CFC12 = 4
      integer :: CH4 = 5
      integer :: HCFC22 = 6
      integer :: H2O = 7
      integer :: NSPECIES = 7
      character(len=ESMF_MAXSTR), dimension(7) :: ITEMNAMES = (/'OX    ', 'N2O   ', 'CFC11 ', 'CFC12 ', 'CH4   ', &
           'HCFC22', 'H2O   '/)

      integer :: climYears
      integer :: begClimYear
      integer :: endClimYear

      integer :: dayOfMonth = -1
      type(ESMF_Time) :: lastTimeHere

      ! Solar orbit, created in Initialize (MAPL2 got it with MAPL_Get(MAPL, ORBIT=),
      ! which has no MAPL3 counterpart; as Solar)
      type(MAPL_SunOrbit) :: orbit
   end type T_Pchem_STATE

   ! Name under which T_Pchem_STATE is attached to the component as a private state
   character(*), parameter :: PRIVATE_STATE = 'Pchem_state'

   ! MAPL2's MAPL_UNDEF (MAPL3's is -huge). TROPP is tested against it, since its
   ! undefined points carry MAPL2's value (inputs converted from MAPL2; as Moist).
   real, parameter :: MAPL2_UNDEF = 1.0e15

contains

   !=============================================================================

   !BOP

   ! !IROUTINE: SetServices

   ! !DESCRIPTION: Sets Initialize and Run services.
   ! \newline
   !

   ! !INTERFACE:

   subroutine SetServices(gc, rc)

      ! !ARGUMENTS:

      type(ESMF_GridComp) :: gc ! gridded component
      integer, intent(out) :: rc ! return code

      !EOP

      !=============================================================================
      !
      ! ErrLog Variables

      character(len=ESMF_MAXSTR) :: IAm
      integer :: STATUS
      character(len=ESMF_MAXSTR) :: COMP_NAME

      ! Local derived type aliases

      type(Chem_Registry) :: chemReg
      type(ESMF_HConfig) :: hconfig

      ! Services each internal subscribes to (<X>_SERVICES; MAPL2: <X>_FRIENDLIES)
      type(StringVector) :: OX_SERVICES
      type(StringVector) :: N2O_SERVICES
      type(StringVector) :: CFC11_SERVICES
      type(StringVector) :: CFC12_SERVICES
      type(StringVector) :: HCFC22_SERVICES
      type(StringVector) :: CH4_SERVICES
      type(StringVector) :: AOA_SERVICES

      character(len=:), allocatable :: providerName

      ! Internals to subscribe to each service (the service_items of its import)
      type(StringVector) :: ADVECTED ! TRADV  (MAPL2: FRIENDLYTO DYNAMICS)
      type(StringVector) :: DIFFUSED ! TRDIFF (MAPL2: FRIENDLYTO TURBULENCE)
      type(StringVector) :: CONVECTED ! MTR    (MAPL2: FRIENDLYTO MOIST)
      type(StringVector) :: ANALYZED ! TRANA  (MAPL2: FRIENDLYTO ANALYSIS)

      logical :: Doing_RATs
      integer :: IO3AINC

      !=============================================================================

      ! Begin...

      ! Get my name and set-up traceback handle
      ! ---------------------------------------

      call ESMF_GridCompGet(gc, NAME=COMP_NAME, _RC)
      IAm = trim(COMP_NAME) // '::SetServices'

      !   Start by loading the Chem Registry
      !   ----------------------------------
      chemReg = Chem_RegistryCreate(STATUS)
      _VERIFY(STATUS)

      !   If not doing PChem, register nothing (MAPL2: GEOS Generic stubs only)
      !   ---------------------------------------------------------------------
      if (.not. chemReg%doing_PC) then
         call Chem_RegistryDestroy(chemReg, _RC)
         if (MAPL_AM_I_ROOT()) &
              print *, trim(IAm) // ': not ACTIVE, defaulting to GG stubs...'
         _RETURN(_SUCCESS)
      end if

      call MAPL_GridCompGetResource(gc, 'ALLOW_PCHEM_AINC_UPDATE', IO3AINC, default=0, _RC)

      ! Set the Initialize and Run entry point
      ! --------------------------------------

      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_INITIALIZE, Initialize, _RC)

      call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_RUN, Run, phase_name='run', _RC)

      ! Second run phase (MAPL2: second ESMF_METHOD_RUN, phase 2); offline use only
      if (IO3AINC/=0) then
         call MAPL_GridCompSetEntryPoint(gc, ESMF_METHOD_RUN, AINC_UPDATE, phase_name='ainc_update', _RC)
      end if

      ! Allocate this instance of the internal state and attach it to the GC
      ! ---------------------------------------------------------------------

      _SET_NAMED_PRIVATE_STATE(gc, T_Pchem_STATE, PRIVATE_STATE)

      ! Set the state variable specs.
      ! -----------------------------

      ! Services each internal subscribes to, one list per species, replacing MAPL2's
      ! <X>_FRIENDLIES (mapl3-friendlies-to-services.md). For example
      !    OX_SERVICES: [TRADV, TRDIFF, MTR, TRANA]
      ! A missing key means no subscriptions (MAPL2's default, PCHEM's own name, made
      ! the internal friendly to no other component).
      !
      ! TODO: per-service lists are recommended over these per-species lists:
      !    TRADV_ITEMS: [OX, N2O, CFC11, CFC12, HCFC22, CH4]
      !    TRANA_ITEMS: [OX]
      ! Each list is then the service_items of its import as read
      ! (MAPL_HConfigAsStringVector), with no sorting by add_services, the same form
      ! MAPL3 configurable components use (TRADV: {class: service, items: [...]});
      ! the ANALYSIS_OX_PROVIDER check becomes "TRANA_ITEMS contains OX", and a
      ! listed species that is not an internal (RATS_PROVIDER not PCHEM) should fail.
      ! A MAPL2 configuration converts by transposing the seven <X>_FRIENDLIES lines.
      call MAPL_GridCompGet(gc, hconfig=hconfig, _RC)
      OX_SERVICES = get_services(hconfig, 'OX_SERVICES', _RC)
      N2O_SERVICES = get_services(hconfig, 'N2O_SERVICES', _RC)
      CFC11_SERVICES = get_services(hconfig, 'CFC11_SERVICES', _RC)
      CFC12_SERVICES = get_services(hconfig, 'CFC12_SERVICES', _RC)
      HCFC22_SERVICES = get_services(hconfig, 'HCFC22_SERVICES', _RC)
      CH4_SERVICES = get_services(hconfig, 'CH4_SERVICES', _RC)
      AOA_SERVICES = get_services(hconfig, 'AOA_SERVICES', _RC)

      !BOS

      ! !IMPORT STATE:

#include "PChem_Import___.h"

      ! TRCHEM: the quantities other components let chemistry update in place (MAPL2:
      ! FRIENDLYTO=CHEMISTRY). Moist subscribes its Q; Run updates it with the water
      ! production and loss. Replaces MAPL2's Q import.
      call MAPL_GridCompAddSpec(gc, &
           state_intent=ESMF_STATEINTENT_EXPORT, &
           short_name='TRCHEM', &
           standard_name='chemically_updated_quantities', &
           itemtype=MAPL_STATEITEM_SERVICE, _RC)

      ! !INTERNAL STATE:

      ! For odd-oxygen only:  Ox is the second member of the analysis bundle, and
      ! if the ANALYSIS_OX_PROVIDER is PCHEM, Ox must subscribe to TRANA (MAPL2: be
      ! friendly to "ANALYSIS"). If Ox is not in TRANA, AGCM will fail after it counts
      ! the number of members in TRANA [ASSERT(NumFriendly == 2)].
      ! --------------------------------------------------------------------------

      call MAPL_GridCompGetResource(gc, 'ANALYSIS_OX_PROVIDER', providerName, default='PCHEM', _RC)

      if (providerName == "PCHEM" .and. .not. contains_item(OX_SERVICES, 'TRANA')) then
         if (MAPL_AM_I_ROOT()) then
            print *, " "
            print *, trim(IAm) // ": OX_SERVICES invalid."
            print *, "      You must at least specify:  OX_SERVICES: [TRANA]"
            print *, "      You may also add other services if desired. Example: [TRADV, TRANA]."
            print *, " "
         end if
         _FAIL('OX_SERVICES must include TRANA when ANALYSIS_OX_PROVIDER is PCHEM')
      end if

      ! Add species to the internal state only if PCHEM is the RATS provider
      ! --------------------------------------------------------------------
      call MAPL_GridCompGetResource(gc, 'RATS_PROVIDER', providerName, default='PCHEM', _RC)

      if (providerName == "PCHEM") then
         Doing_RATs = .true.
      else
         Doing_RATs = .false.
      end if

#include "PChem_Internal___.h"

      ! Service subscriptions (replace MAPL2's FRIENDLYTO=<X>_FRIENDLIES on the
      ! internals). The six species are internals only if PCHEM is the RATS
      ! provider, so their lists are used only then (MAPL2 likewise ignored their
      ! friendlies); AOA always is.
      ! ---------------------------------------------------------------------------
      if (Doing_RATs) then
         call add_services('OX', OX_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)
         call add_services('N2O', N2O_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)
         call add_services('CFC11', CFC11_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)
         call add_services('CFC12', CFC12_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)
         call add_services('HCFC22', HCFC22_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)
         call add_services('CH4', CH4_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)
      end if
      call add_services('AOA', AOA_SERVICES, ADVECTED, DIFFUSED, CONVECTED, ANALYZED, _RC)

      ! Advection: DynCore's TRADV
      call add_service_import(gc, 'TRADV', 'advected_quantities', ADVECTED, _RC)
      ! Turbulent diffusion: placeholder name (as Moist), Turbulence is not ported
      call add_service_import(gc, 'TRDIFF', 'turbulently_diffused_quantities', DIFFUSED, _RC)
      ! Convective transport: Moist's MTR
      call add_service_import(gc, 'MTR', 'tracers_for_moist', CONVECTED, _RC)
      ! Analysis: MAPL2's TRANA bundle name (as Moist), the AGCM is not ported
      call add_service_import(gc, 'TRANA', 'analyzed_quantities', ANALYZED, _RC)

      ! !EXPORT STATE:

      ! Add species exports only if PCHEM is the RATS provider
      ! ------------------------------------------------------
#include "PChem_Export___.h"

      !EOS

      _RETURN(_SUCCESS)

   end subroutine SetServices

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !BOP

   ! !IROUTINE: INITIALIZE

   ! !DESCRIPTION: The Initialize method of Pchem gridded component.
   !   It reads the production-loss file, which by default is
   !   {\tt pchem\_clim.dat}, but can be overridden from the configuration.
   !   This version reads zonal-mean monthly climatologies and interpolates them to
   !   the latitudes of the component's natural grid, which is the inherited grid.
   !   \newline
   !

   ! !INTERFACE:

   subroutine Initialize(gc, import, export, clock, rc)

      ! !ARGUMENTS:

      type(ESMF_GridComp) :: gc ! Gridded component
      type(ESMF_State) :: import ! Import state
      type(ESMF_State) :: export ! Export state
      type(ESMF_Clock) :: clock ! The clock
      integer, intent(out) :: rc ! Error code

      !EOP

      ! ErrLog Variables

      character(len=ESMF_MAXSTR) :: IAm
      integer :: STATUS
      character(len=ESMF_MAXSTR) :: COMP_NAME

      ! Local derived type aliases

      type(T_Pchem_STATE), pointer :: PCHEM_state
      type(ESMF_Time) :: PRVMONTH
      type(ESMF_Alarm) :: PCHEM_ALARM
      type(ESMF_VM) :: VM
#ifdef PRINT_STATES
      type(ESMF_State) :: INTERNAL
#endif

      character(len=:), allocatable :: PCHEMFILE
      character(len=:), allocatable :: providerName
      integer :: UNIT
      integer :: NSPECIES
      integer :: dimid, varid, climYears
      logical :: Doing_RATs

      integer :: H2O_ProdLoss
      logical :: USE_H2O_ProdLoss

      ! Orbital parameters: labels and defaults of MAPL_SunOrbitCreateFromConfig
      ! (base/SunOrbit.F90), read with MAPL_GridCompGetResource as Solar does, since
      ! that function needs an ESMF_Config
      real :: eccentricity, obliquity, perihelion
      integer :: equinox
      logical :: eot, orbit_anal2b
      integer :: orb2b_ref_yyyymmdd, orb2b_ref_hhmmss
      integer :: orb2b_equinox_yyyymmdd, orb2b_equinox_hhmmss
      real :: orb2b_yearlen, orb2b_ecc_ref, orb2b_ecc_rate
      real :: orb2b_obq_ref, orb2b_obq_rate
      real :: orb2b_lambdap_ref, orb2b_lambdap_rate

      !=============================================================================

      ! Begin...

      ! Get the target components name and set-up traceback handle.
      ! -----------------------------------------------------------

      call ESMF_GridCompGet(gc, NAME=COMP_NAME, VM=VM, _RC)
      IAm = trim(COMP_NAME) // '::Initialize'

      ! Start timer
      !------------

      call MAPL_GridCompTimerStart(gc, "INITIALIZE", _RC)

      ! Get my private state from the component
      !----------------------------------------

      _GET_NAMED_PRIVATE_STATE(gc, T_Pchem_STATE, PRIVATE_STATE, PCHEM_state)

      call MAPL_GridCompTimerStart(gc, "TOTAL", _RC)

      ! Solar orbit (MAPL2: created by MAPL from the same resources, fetched in Run
      ! with MAPL_Get(MAPL, ORBIT=)); as Solar's Initialize
      !-----------------------------------------------------------------------------

      call MAPL_GridCompGetResource(gc, "ECCENTRICITY", eccentricity, default=0.0167, _RC)
      call MAPL_GridCompGetResource(gc, "OBLIQUITY", obliquity, default=23.45, _RC)
      call MAPL_GridCompGetResource(gc, "PERIHELION", perihelion, default=102.0, _RC)
      call MAPL_GridCompGetResource(gc, "EQUINOX", equinox, default=80, _RC)
      call MAPL_GridCompGetResource(gc, "EOT", eot, default=.false., _RC)
      call MAPL_GridCompGetResource(gc, "ORBIT_ANAL2B", orbit_anal2b, default=.false., _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_YEARLEN", orb2b_yearlen, default=365.2596, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_REF_YYYYMMDD", orb2b_ref_yyyymmdd, default=20000101, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_REF_HHMMSS", orb2b_ref_hhmmss, default=115856, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_ECC_REF", orb2b_ecc_ref, default=0.016710, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_ECC_RATE", orb2b_ecc_rate, default=-4.2e-5, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_OBQ_REF", orb2b_obq_ref, default=23.44, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_OBQ_RATE", orb2b_obq_rate, default=-1.3e-2, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_LAMBDAP_REF", orb2b_lambdap_ref, default=282.947, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_LAMBDAP_RATE", orb2b_lambdap_rate, default=1.7195, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_EQUINOX_YYYYMMDD", orb2b_equinox_yyyymmdd, default=20000320, _RC)
      call MAPL_GridCompGetResource(gc, "ORB2B_EQUINOX_HHMMSS", orb2b_equinox_hhmmss, default=73500, _RC)

      PCHEM_state%orbit = MAPL_SunOrbitCreate( &
           clock, eccentricity, obliquity, perihelion, equinox, &
           eot, orbit_anal2b, orb2b_yearlen, &
           orb2b_ref_yyyymmdd, orb2b_ref_hhmmss, &
           orb2b_ecc_ref, orb2b_ecc_rate, &
           orb2b_obq_ref, orb2b_obq_rate, &
           orb2b_lambdap_ref, orb2b_lambdap_rate, &
           orb2b_equinox_yyyymmdd, orb2b_equinox_hhmmss, &
           FIX_SUN=.false., _RC)

      ! Is PCHEM the RATs provider?
      ! ---------------------------
      call MAPL_GridCompGetResource(gc, 'RATS_PROVIDER', providerName, default='PCHEM', _RC)

      if (providerName == "PCHEM") then
         Doing_RATs = .true.
      else
         Doing_RATs = .false.
      end if

      NeedRATsFile: if (Doing_RATs) then

         ! Get file for monthly climatology of production rates and loss frequencies.
         !---------------------------------------------------------------------------

         call MAPL_GridCompGetResource(gc, 'pchem_clim', PCHEMFILE, default='pchem_clim.dat', _RC)

         ! Let us know if the above file contains more than one year of data
         !------------------------------------------------------------------

         call MAPL_GridCompGetResource(gc, 'pchem_clim_years', PCHEM_state%climYears, default=1, _RC)

         call MAPL_GridCompGetResource(gc, 'H2O_ProdLoss', H2O_ProdLoss, default=0, _RC)

         USE_H2O_ProdLoss = H2O_ProdLoss /= 0

         call MAPL_GridCompTimerStart(gc, "-Read Header", _RC)

         if (MAPL_AM_I_ROOT()) then
            STATUS = NF90_OPEN(trim(PCHEMFILE), NF90_NOWRITE, UNIT)
            _ASSERT(STATUS == NF90_NOERR, 'Error opening file ' // trim(PCHEMFILE) // ': ' // trim(NF90_STRERROR(STATUS)))

            ! Read various dimension and global information including
            ! number of levels, and the number of species in the PCHEMFILE.
            !--------------------------------------------------------------

            STATUS = NF90_INQ_DIMID(UNIT, 'lat', dimid)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting dimid for lat: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_INQUIRE_DIMENSION(UNIT, dimid, len=PCHEM_state%NLATS)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting dimlen for lat: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_INQ_DIMID(UNIT, 'lev', dimid)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting dimid for lev: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_INQUIRE_DIMENSION(UNIT, dimid, len=PCHEM_state%NLEVS)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting dimlen for lev: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_GET_ATT(UNIT, NF90_GLOBAL, 'NSPECIES', NSPECIES)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting NSPECIES: ' // trim(NF90_STRERROR(STATUS)))
            _ASSERT(PCHEM_state%NSPECIES == NSPECIES, 'NSPECIES in '//trim(PCHEMFILE)//' does not match the 7 species PCHEM expects')

            ! If multiple climYears, the second record tells us starting and ending year and number of years
            !-----------------------------------------------------------------------------------------------

            if (PCHEM_state%climYears == 1) then
               PCHEM_state%begClimYear = 1
               PCHEM_state%endClimYear = 1
            else
               STATUS = NF90_GET_ATT(UNIT, NF90_GLOBAL, 'begClimYear', PCHEM_state%begClimYear)
               _ASSERT(STATUS == NF90_NOERR, 'Error getting begClimYear: ' // trim(NF90_STRERROR(STATUS)))
               STATUS = NF90_GET_ATT(UNIT, NF90_GLOBAL, 'endClimYear', PCHEM_state%endClimYear)
               _ASSERT(STATUS == NF90_NOERR, 'Error getting endClimYear: ' // trim(NF90_STRERROR(STATUS)))
               STATUS = NF90_GET_ATT(UNIT, NF90_GLOBAL, 'climYears', climYears)
               _ASSERT(STATUS == NF90_NOERR, 'Error getting climYears: ' // trim(NF90_STRERROR(STATUS)))

               if (climYears /= PCHEM_state%climYears) then
                  print *, " "
                  print *, trim(IAm) // ": Problem with " // trim(PCHEMFILE)
                  print *, "Expecting ", PCHEM_state%climYears, " years but there are ", climYears
                  _FAIL('climYears in '//trim(PCHEMFILE)//' does not match pchem_clim_years')
               end if
            end if

            ! Allocate and read PCHEMFILE's latitudes (radians) and pressures (Pa).
            !----------------------------------------------------------------------
         end if ! MAPL_am_I_root

         call MAPL_CommsBcast(VM, PCHEM_state%NLATS, 1, 0, _RC)
         call MAPL_CommsBcast(VM, PCHEM_state%NLEVS, 1, 0, _RC)
         call MAPL_CommsBcast(VM, PCHEM_state%begClimYear, 1, 0, _RC)
         call MAPL_CommsBcast(VM, PCHEM_state%endClimYear, 1, 0, _RC)

         allocate(PCHEM_state%LATS(PCHEM_state%NLATS), _STAT)
         allocate(PCHEM_state%LEVS(PCHEM_state%NLEVS), _STAT)

         if (MAPL_AM_I_ROOT()) then

            STATUS = NF90_INQ_VARID(UNIT, 'lat', varid)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for lat: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%LATS)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting values for lat: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_INQ_VARID(UNIT, 'lev', varid)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for lev: ' // trim(NF90_STRERROR(STATUS)))
            STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%LEVS)
            _ASSERT(STATUS == NF90_NOERR, 'Error getting values for lev: ' // trim(NF90_STRERROR(STATUS)))
         end if ! MAPL_am_I_root

         call MAPL_CommsBcast(VM, PCHEM_state%LATS, size(PCHEM_state%LATS), 0, _RC)
         call MAPL_CommsBcast(VM, PCHEM_state%LEVS, size(PCHEM_state%LEVS), 0, _RC)

         ! Only root opened the file (MAPL2 closed an unset unit on every rank and
         ! ignored the result)
         if (MAPL_AM_I_ROOT()) then
            STATUS = NF90_CLOSE(UNIT)
            _ASSERT(STATUS == NF90_NOERR, 'Error closing file ' // trim(PCHEMFILE) // ': ' // trim(NF90_STRERROR(STATUS)))
         end if
         call MAPL_GridCompTimerStop(gc, "-Read Header", _RC)

         ! Allocate concentration and production rates and loss frequencies.
         ! For now, in the case of multiple climYears, we will not allow P and L.
         !-----------------------------------------------------------------------

         allocate(PCHEM_state%MNCV(PCHEM_state%NLATS, PCHEM_state%NLEVS, PCHEM_state%NSPECIES, 2), _STAT)
         PCHEM_state%MNCV = Z'7FA00000'

         if (PCHEM_state%climYears == 1) then
            allocate(PCHEM_state%MNPL(PCHEM_state%NLATS, PCHEM_state%NLEVS, PCHEM_state%NSPECIES, 2, 2), _STAT)
            PCHEM_state%MNPL = Z'7FA00000'
         end if

         if (USE_H2O_ProdLoss) then
            allocate(PCHEM_state%H2OprRate(PCHEM_state%NLATS, PCHEM_state%NLEVS, 2), _STAT)
            PCHEM_state%H2OprRate = Z'7FA00000'

            allocate(PCHEM_state%H2OlsRate(PCHEM_state%NLATS, PCHEM_state%NLEVS, 2), _STAT)
            PCHEM_state%H2OlsRate = Z'7FA00000'
         end if

         ! Setting the alarm to ringing will reinitialize all data during first run.
         ! Created on PCHEM's own clock, as MAPL2 (a component alarm, not the run alarm)
         !-------------------------------------------------------------------------

         call ESMF_TimeSet(PRVMONTH, YY=1869, MM=1, DD=1, H=0, M=0, S=0, _RC)
         PCHEM_ALARM = ESMF_AlarmCreate(NAME='REFRESH_PCHEM_SPECIES', CLOCK=clock, &
              ringTime=PRVMONTH, sticky=.false., _RC)
         call ESMF_AlarmRingerOn(PCHEM_ALARM, _RC)

      end if NeedRATsFile

      ! Time
      !-----
      call ESMF_ClockGet(clock, currTime=PCHEM_state%lastTimeHere, _RC)

#ifdef PRINT_STATES

      !   Print what my states are
      !   ------------------------
      call MAPL_GridCompGetInternalState(gc, INTERNAL, _RC)
      if (MAPL_AM_I_ROOT()) then

         print *, trim(IAm) // ": IMPORT State"
         call ESMF_StatePrint(IMPORT)
         print *, trim(IAm) // ": INTERNAL State"
         call ESMF_StatePrint(INTERNAL)
         print *, trim(IAm) // ": EXPORT State"
         call ESMF_StatePrint(EXPORT)

      end if

#endif

      call MAPL_GridCompTimerStop(gc, "TOTAL", _RC)
      call MAPL_GridCompTimerStop(gc, "INITIALIZE", _RC)

      ! All Done
      !---------

      _RETURN(_SUCCESS)
      _UNUSED_DUMMY(import)
      _UNUSED_DUMMY(export)
   end subroutine Initialize

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !BOP

   ! !IROUTINE: RUN

   ! !DESCRIPTION: Updates mixing ratios of Ox, CH4, N2O, CFC11, CFC12, HCFC22.
   !    For each species, it either updates a state variable based on tabled
   !    production rates and loss times or based on tabled climatological values.
   !    The latter is performed when a non-zero relaxation time for the species
   !    is found in the configuration. The relaxation times (in seconds) can be specified
   !    with the labels XX\_RELAXTIME:, for example CFC12\_RELAXTIME:. The default
   !    is zero, which results in doing a production-loss calculation. To fix
   !    the species to climatology, simply specify a very short relaxation time.
   !    Since the udpate is done implicitly, this can be done safely.
   ! \newline
   !

   ! !INTERFACE:

   subroutine Run(GC, IMPORT, EXPORT, CLOCK, RC)

      ! !ARGUMENTS:

      type(ESMF_GridComp) :: GC ! Gridded component
      type(ESMF_State) :: IMPORT ! Import state
      type(ESMF_State) :: EXPORT ! Export state
      type(ESMF_Clock) :: CLOCK ! The clock
      integer, intent(out) :: RC ! Error code:

      !EOP

      ! ErrLog Variables

      character(len=ESMF_MAXSTR) :: IAm
      integer :: STATUS
      character(len=ESMF_MAXSTR) :: COMP_NAME

      ! Local derived types

      type(ESMF_State) :: INTERNAL
      type(T_Pchem_STATE), pointer :: PCHEM_state
      type(ESMF_Time) :: currTime, dummyTIME
      type(ESMF_Alarm) :: PCHEM_ALARM
      type(ESMF_VM) :: VM
      type(ESMF_Grid) :: grid

      ! Local scalars

      integer :: IM, JM, LM, L
      integer :: INDX1, INDX2, NLEVS, NLATS
      integer :: N
      integer :: YY, MM, DD
      integer :: CCYY
      integer :: start(3), cnt(3), UNIT, K, varid, comm, info
      real :: FAC
      real :: DT

      character(len=:), allocatable :: PCHEMFILE
      character(len=ESMF_MAXSTR) :: FieldName

      ! pointers to import

      real, pointer, dimension(:, :, :) :: PLE
      real, pointer, dimension(:, :, :) :: H2O
      real, pointer, dimension(:, :) :: TROPP

      ! pointers to internal

      real, pointer, dimension(:, :, :) :: OX
      real, pointer, dimension(:, :, :) :: CFC11
      real, pointer, dimension(:, :, :) :: CFC12
      real, pointer, dimension(:, :, :) :: HCFC22
      real, pointer, dimension(:, :, :) :: CH4
      real, pointer, dimension(:, :, :) :: N2O
      real, pointer, dimension(:, :, :) :: AOA

      ! pointers to export

      real, pointer, dimension(:, :, :) :: O3
      real, pointer, dimension(:, :, :) :: O3PPMV
      real, pointer, dimension(:, :) :: TO3
      real, pointer, dimension(:, :) :: TTO3

      ! scratch arrays

      real, allocatable :: PL(:, :, :)
      real, allocatable :: PROD_INT(:, :, :)
      real, allocatable :: LOSS_INT(:, :, :)

      real, allocatable :: LOSS_SWV(:, :, :)

      real, allocatable :: PROD(:, :)
      real, allocatable :: LOSS(:, :)
      real, allocatable :: PROD1(:, :)
      real, allocatable :: LOSS1(:, :)
      real, allocatable :: ZTH(:, :)
      real, allocatable :: O3VMR(:, :)
      real, allocatable :: WRK(:, :)
      real, allocatable :: WGT(:, :)

      ! grid coordinates (radians)

      real, allocatable :: LATS(:, :)
      real, allocatable :: LONS(:, :)

      ! scratch for the edge-field bounds remap
      real, pointer, contiguous, dimension(:, :, :) :: p3d

      ! There are 2.69E+20 molecules per Dobson
      ! ----------------------------------------

      real, parameter :: DOBSONS_PER_MOLE = MAPL_AVOGAD / 2.69E+20

      type(ESMF_Time) :: midMonth
      type(ESMF_TimeInterval) :: oneMonth

      character(len=:), allocatable :: providerName
      logical :: Doing_RATs

      logical :: USE_H2O_ProdLoss
      integer :: H2O_ProdLoss

      !=============================================================================

      ! Begin...

      ! Get the target components name and set-up traceback handle.
      ! -----------------------------------------------------------

      IAm = "Run"
      call ESMF_GridCompGet(GC, NAME=COMP_NAME, VM=VM, _RC)
      IAm = trim(COMP_NAME) // "::Run"

      ! Start timer
      !------------

      call MAPL_GridCompTimerStart(GC, "TOTAL", _RC)
      call MAPL_GridCompTimerStart(GC, "RUN", _RC)

      ! The time step. MAPL2 took it from the run alarm's ring interval; MAPL3 runs
      ! PCHEM on its own clock, whose time step is that interval.
      ! ----------------------------------------------------------------------------

      call MAPL_ClockGet(CLOCK, dt=DT, _RC)

      ! Retrieve the pointer to the private internal state
      !---------------------------------------------------

      _GET_NAMED_PRIVATE_STATE(GC, T_Pchem_STATE, PRIVATE_STATE, PCHEM_state)

      ! Get parameters from generic state (MAPL2: MAPL_Get(MAPL, IM=, JM=, LM=,
      ! LONS=, LATS=, ORBIT=, INTERNAL_ESMF_STATE=)).
      !------------------------------------------------------------------------

      call MAPL_GridCompGet(GC, num_levels=LM, grid=grid, _RC)
      call MAPL_GridGet(grid, IM=IM, JM=JM, _RC)
      call MAPL_GridGetCoordinates(grid, longitudes=LONS, latitudes=LATS, _RC)
      call MAPL_GridCompGetInternalState(GC, INTERNAL, _RC)

      ! Time
      !-----
      call ESMF_ClockGet(CLOCK, currTime=currTime, _RC)

      call MAPL_GridCompGetResource(GC, 'H2O_ProdLoss', H2O_ProdLoss, default=0, _RC)

      USE_H2O_ProdLoss = H2O_ProdLoss /= 0

      ! Is PCHEM the RATs provider?
      ! ---------------------------
      call MAPL_GridCompGetResource(GC, 'RATS_PROVIDER', providerName, default='PCHEM', _RC)

      if (providerName == "PCHEM") then
         Doing_RATs = .true.
      else
         Doing_RATs = .false.
      end if

      ProvidingRATs: if (Doing_RATs) then

         ! Allocate space for interpolation
         !---------------------------------

         NLEVS = PCHEM_state%NLEVS
         NLATS = PCHEM_state%NLATS

         allocate(PROD_INT(IM, JM, LM), _STAT)
         allocate(LOSS_INT(IM, JM, LM), _STAT)

         if (USE_H2O_ProdLoss) then
            allocate(LOSS_SWV(IM, JM, LM), _STAT)
         end if

         allocate(PL(IM, JM, LM), _STAT)
         allocate(PROD(IM, NLEVS), _STAT)
         allocate(LOSS(IM, NLEVS), _STAT)
         allocate(PROD1(NLATS, NLEVS), _STAT)
         allocate(LOSS1(NLATS, NLEVS), _STAT)

         ! Time interpolation parameters
         ! -----------------------------

         call MAPL_ClimInterpFac(CLOCK, INDX1, INDX2, FAC, _RC)

         ! Read bracketing months, make sure INDX1 and INDX2 are in range. Annual
         ! cycle is preserved for years that precede and succeed the climatology.
         ! ----------------------------------------------------------------------

         N = 12 * PCHEM_state%climYears

         call ESMF_TimeGet(currTime, YY=YY, MM=MM, DD=DD, _RC)

         CCYY = YY
         if (CCYY < PCHEM_state%begClimYear) CCYY = PCHEM_state%begClimYear
         if (CCYY > PCHEM_state%endClimYear) CCYY = PCHEM_state%endClimYear

         INDX1 = INDX1 + (CCYY - PCHEM_state%begClimYear) * 12
         INDX2 = INDX2 + (CCYY - PCHEM_state%begClimYear) * 12

         if (MM == 1 .and. INDX1 > INDX2) INDX1 = INDX1 - 12
         if (MM == 12 .and. INDX2 < INDX1) INDX2 = INDX2 + 12

         if (INDX1 == 0) INDX1 = 12
         if (YY < PCHEM_state%begClimYear .and. INDX2 > 12) INDX2 = 1

         if (INDX2 == N + 1) INDX2 = N - 11
         if (YY > PCHEM_state%endClimYear .and. INDX1 == N - 12) INDX1 = N

         call ESMF_ClockGetAlarm(CLOCK, 'REFRESH_PCHEM_SPECIES', PCHEM_ALARM, _RC)

         if (currTime < PCHEM_state%lastTimeHere) then
            ! this should have not happen, unless we are doing replay and rewind clock
            call ESMF_AlarmRingerOn(PCHEM_ALARM, _RC)
         end if

         if (ESMF_AlarmIsRinging(PCHEM_ALARM)) then

            call ESMF_AlarmRingerOff(PCHEM_ALARM, _RC)

            call MAPL_GridCompTimerStop(GC, "RUN", _RC)
            call MAPL_GridCompTimerStart(GC, "-Read Species", _RC)
            call MAPL_GridCompGetResource(GC, 'pchem_clim', PCHEMFILE, default='pchem_clim.dat', _RC)

            call ESMF_VMGet(VM, mpiCommunicator=comm, _RC)

            if (MAPL_AM_I_ROOT()) then
               STATUS = NF90_OPEN(trim(PCHEMFILE), NF90_NOWRITE, UNIT)
               _ASSERT(STATUS == NF90_NOERR, 'Error opening file ' // trim(PCHEMFILE) // ': ' // trim(NF90_STRERROR(STATUS)))

               start(1) = 1
               start(2) = 1
               cnt(1) = PCHEM_state%NLATS
               cnt(2) = PCHEM_state%NLEVS
               cnt(3) = 1

               do K = 1, PCHEM_state%NSPECIES
                  FieldName = PCHEM_state%ITEMNAMES(K)
                  STATUS = NF90_INQ_VARID(UNIT, trim(FieldName), varid)
                  _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for variable ' // trim(FieldName) // ': ' // trim(NF90_STRERROR(STATUS)))
                  ! Need two separate reads because INDX2 isn't always sequentially after INDX1, otherwise
                  ! we could combine the reads into one
                  start(3) = INDX1
                  STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%MNCV(:, :, K, 1), start, cnt)
                  _ASSERT(STATUS == NF90_NOERR, 'Error reading lower bracket month: ' // trim(NF90_STRERROR(STATUS)))
                  start(3) = INDX2
                  STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%MNCV(:, :, K, 2), start, cnt)
                  _ASSERT(STATUS == NF90_NOERR, 'Error reading upper bracket month: ' // trim(NF90_STRERROR(STATUS)))

                  ! Convert H2O to mass fraction.
                  !------------------------------
                  if (K == PCHEM_state%H2O) then
                     PCHEM_state%MNCV(:, :, K, 1) = PCHEM_state%MNCV(:, :, K, 1) * (MAPL_H2OMW / MAPL_AIRMW)
                     PCHEM_state%MNCV(:, :, K, 2) = PCHEM_state%MNCV(:, :, K, 2) * (MAPL_H2OMW / MAPL_AIRMW)
                  end if

                  ! Production rates and loss frequencies. If multiple climYears, simply set to zero.
                  ! ---------------------------------------------------------------------------------
                  if (PCHEM_state%climYears == 1) then

                     STATUS = NF90_INQ_VARID(UNIT, trim(FieldName) // '_PROD', varid)
                     _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for variable ' // trim(FieldName) // '_PROD: ' // trim(NF90_STRERROR(STATUS)))
                     start(3) = INDX1
                     STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%MNPL(:, :, K, 1, 1), start, cnt)
                     _ASSERT(STATUS == NF90_NOERR, 'Error reading lower bracket month for production: ' // trim(NF90_STRERROR(STATUS)))
                     start(3) = INDX2
                     STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%MNPL(:, :, K, 1, 2), start, cnt)
                     _ASSERT(STATUS == NF90_NOERR, 'Error reading upper bracket month for production: ' // trim(NF90_STRERROR(STATUS)))
                     if (K == PCHEM_state%H2O) PCHEM_state%MNPL(:, :, K, 1, 1) = PCHEM_state%MNPL(:, :, K, 1, 1) &
                          * (MAPL_H2OMW / MAPL_AIRMW)
                     if (K == PCHEM_state%H2O) PCHEM_state%MNPL(:, :, K, 1, 2) = PCHEM_state%MNPL(:, :, K, 1, 2) &
                          * (MAPL_H2OMW / MAPL_AIRMW)
                     ! Loss
                     ! ----
                     STATUS = NF90_INQ_VARID(UNIT, trim(FieldName) // '_LOSS', varid)
                     _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for variable ' // trim(FieldName) // '_LOSS: ' // trim(NF90_STRERROR(STATUS)))
                     start(3) = INDX1
                     STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%MNPL(:, :, K, 2, 1), start, cnt)
                     _ASSERT(STATUS == NF90_NOERR, 'Error reading lower bracket month for loss: ' // trim(NF90_STRERROR(STATUS)))
                     start(3) = INDX2
                     STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%MNPL(:, :, K, 2, 2), start, cnt)
                     _ASSERT(STATUS == NF90_NOERR, 'Error reading upper bracket month for loss: ' // trim(NF90_STRERROR(STATUS)))
                  end if

               end do

               !fli2 Read H2O production and loss rate if use_h2o_prodloss
               if (USE_H2O_ProdLoss) then

                  STATUS = NF90_INQ_VARID(UNIT, 'H2OprRate', varid)
                  _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for variable H2OprRate: ' // trim(NF90_STRERROR(STATUS)))
                  start(3) = INDX1
                  STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%H2OprRate(:, :, 1), start, cnt)
                  _ASSERT(STATUS == NF90_NOERR, 'Error reading lower bracket month: ' // trim(NF90_STRERROR(STATUS)))
                  start(3) = INDX2
                  STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%H2OprRate(:, :, 2), start, cnt)
                  _ASSERT(STATUS == NF90_NOERR, 'Error reading upper bracket month: ' // trim(NF90_STRERROR(STATUS)))

                  STATUS = NF90_INQ_VARID(UNIT, 'H2OlsRate', varid)
                  _ASSERT(STATUS == NF90_NOERR, 'Error getting varid for variable H2OlsRate: ' // trim(NF90_STRERROR(STATUS)))
                  start(3) = INDX1
                  STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%H2OlsRate(:, :, 1), start, cnt)
                  _ASSERT(STATUS == NF90_NOERR, 'Error reading lower bracket month: ' // trim(NF90_STRERROR(STATUS)))
                  start(3) = INDX2
                  STATUS = NF90_GET_VAR(UNIT, varid, PCHEM_state%H2OlsRate(:, :, 2), start, cnt)
                  _ASSERT(STATUS == NF90_NOERR, 'Error reading upper bracket month: ' // trim(NF90_STRERROR(STATUS)))

               end if

               STATUS = NF90_CLOSE(UNIT)
               _VERIFY(STATUS)

            end if ! MAPL_am_I_root
            call MPI_Bcast(PCHEM_state%MNCV, size(PCHEM_state%MNCV), MPI_REAL, 0, comm, STATUS)
            _VERIFY(STATUS)
            if (PCHEM_state%climYears == 1) then
               call MPI_Bcast(PCHEM_state%MNPL, size(PCHEM_state%MNPL), MPI_REAL, 0, comm, STATUS)
               _VERIFY(STATUS)
            end if

            call MAPL_GridCompTimerStop(GC, "-Read Species", _RC)
            call MAPL_GridCompTimerStart(GC, "RUN", _RC)

            call ESMF_TimeIntervalSet(oneMonth, MM=1, _RC)
            call ESMF_TimeGet(currTime, midMonth=midMonth, _RC)

            if (currTime < midMonth) then
               dummyTIME = currTime
            else
               dummyTIME = currTime + oneMonth
            end if
            call ESMF_TimeGet(dummyTIME, midMonth=midMonth, _RC)
            call ESMF_AlarmSet(PCHEM_ALARM, ringTime=midMonth, _RC)

#ifdef DEBUG
            if (MAPL_AM_I_ROOT()) then
               print*, 'Next ring time for SPECIES Alarm is'
               call ESMF_TimePrint(midMonth, options="string", _RC)
            end if
#endif

         end if

         ! Verify INDX1 and INDX2 once a day
         ! ---------------------------------
         if (PCHEM_state%dayOfMonth /= DD) then
            if (MAPL_AM_I_ROOT()) then
               print *, " "
               print *, trim(IAm) // ": Indices selected from climatology are ", INDX1, INDX2
               print *, " "
            end if
            PCHEM_state%dayOfMonth = DD
         end if

         ! Obtain GEOS5 mid-layer pressures from layer edge pressures (Pa).
         !-----------------------------------------------------------------

         call MAPL_StateGetPointer(IMPORT, TROPP, 'TROPP', _RC)
         call MAPL_StateGetPointer(IMPORT, PLE, 'PLE', _RC)
         ! MAPL3 edge pointers are 1-based; this code indexes PLE from 0 (as MAPL2)
         p3d => PLE; PLE(1:IM, 1:JM, 0:LM) => p3d

         PL = 0.5 * (PLE(:, :, 0:LM - 1) + PLE(:, :, 1:LM))

         ! Update
         !-------

         call UPDATE(PCHEM_state%CH4, 'CH4', CH4, _RC) ! CH4=   1.75e-6
         call UPDATE(PCHEM_state%N2O, 'N2O', N2O, _RC) ! N2O=   0.28e-6
         call UPDATE(PCHEM_state%CFC11, 'CFC11', CFC11, _RC) ! CFC11= 0.30e-9
         call UPDATE(PCHEM_state%CFC12, 'CFC12', CFC12, _RC) ! CFC12= 0.50e-9
         call UPDATE(PCHEM_state%HCFC22, 'HCFC22', HCFC22, _RC) ! HCFC22= 0.20e-9
         call UPDATE(PCHEM_state%OX, 'OX', OX, _RC)

         ! Water
         !------

         ! Q is updated only if a subscriber put it in TRCHEM (MAPL2: only if the Q import
         ! was friendly to CHEMISTRY).
         call get_chem_updated_q(IMPORT, EXPORT, H2O, _RC)
         if (associated(H2O)) then

            if (USE_H2O_ProdLoss) then
               call UPDATE_H2O_PL('H2O', H2O, _RC)
            else
               call UPDATE(PCHEM_state%H2O, 'H2O', H2O, _RC)
            end if

         end if

         ! Ozone
         !------

         call MAPL_StateGetPointer(EXPORT, O3, 'O3', _RC)
         call MAPL_StateGetPointer(EXPORT, O3PPMV, 'O3PPMV', _RC)
         call MAPL_StateGetPointer(EXPORT, TO3, 'TO3', _RC)
         call MAPL_StateGetPointer(EXPORT, TTO3, 'TTO3', _RC)

         if (associated(O3) .or. associated(O3PPMV)) then

            allocate(ZTH(IM, JM), _STAT)
            allocate(O3VMR(IM, JM), _STAT)
            allocate(WRK(IM, JM), _STAT)
            allocate(WGT(IM, JM), _STAT)

            call MAPL_SunGetInsolation(LONS, LATS, &
                 PCHEM_state%orbit, ZTH, O3VMR, CLOCK=CLOCK, & ! I dont need SLR, but it is not optional.
                 _RC)

            if (associated(TO3)) TO3 = 0.00
            if (associated(TTO3)) TTO3 = 0.00

            do L = 1, LM

               ! -----------------------------------------------------------------
               ! Mesospheric Ozone Photolysis Parameterization
               ! -----------------------------------------------------------------
               ! In the mesosphere (P < 100 Pa), Odd Oxygen (OX) partitions into O and O3.
               ! During the day, photolysis reduces the O3 fraction.
               ! 1. We use a smooth ramp based on Zenith angle (ZTH) across the terminator.

               where (PL(:, :, L) < 100.0)
                  ! Smooth daylight weight: 0.0 in dark, ramps to 1.0 shortly after sunrise
                  ! (Assuming ZTH is cosine of zenith angle, ZTH/0.1 ramps up by ~84 deg)
                  O3VMR = OX(:, :, L) * (1.0 - MAX(0.0, MIN(1.0, ZTH / 0.10)) &
                       * (1.0 - exp(-1.5 * (log10(PL(:, :, L)) - 2.0)**2)))
                  elsewhere
                  O3VMR = OX(:, :, L)
               end where

               if (associated(O3)) O3(:, :, L) = O3VMR * (MAPL_O3MW / MAPL_AIRMW)
               if (associated(O3PPMV)) O3PPMV(:, :, L) = O3VMR * 1.e6

               ! Total ozone.  Sum on layer the following:
               !   O3(vmr) * Avogadro's number * dp / ( mwt air * g ),
               !   which yields the number of molecules m^{-2}.
               ! ---------------------------------------------------

               if (associated(TTO3) .or. associated(TO3)) then
                  WRK = O3VMR * (PLE(:, :, L) - PLE(:, :, L - 1)) * (DOBSONS_PER_MOLE / (MAPL_AIRMW * MAPL_GRAV))

                  if (associated(TO3)) TO3 = TO3 + WRK

                  if (associated(TTO3)) then
                     WGT = MAX(0.0, MIN(1.0, (PLE(:, :, L) - TROPP) / (PLE(:, :, L) - PLE(:, :, L - 1))))
                     TTO3 = TTO3 + WRK * WGT
                  end if
               end if

            end do

            if (associated(TTO3)) then
               ! TROPP's undefined value is MAPL2's (MAPL2_UNDEF); TTO3 gets MAPL3's
               where (TROPP == MAPL2_UNDEF) TTO3 = MAPL_UNDEF
            end if

            deallocate(ZTH)
            deallocate(O3VMR)
            deallocate(WRK)
            deallocate(WGT)

         end if

      end if ProvidingRATs

      ! Age of air
      !-----------

      call MAPL_StateGetPointer(INTERNAL, AOA, 'AOA', _RC)

      AOA = AOA + (DT / 86400.0)
      AOA(:, :, LM) = 0.0

      PCHEM_state%lastTimeHere = currTime

      ! Clean-up
      !---------

      if (Doing_RATs) then
         deallocate(PROD_INT)
         deallocate(LOSS_INT)

         if (USE_H2O_ProdLoss) then
            deallocate(LOSS_SWV)
         end if

         deallocate(PL)
         deallocate(PROD)
         deallocate(LOSS)
         deallocate(PROD1)
         deallocate(LOSS1)
      end if

      ! Stop timer
      !-----------

      call MAPL_GridCompTimerStop(GC, "RUN", _RC)
      call MAPL_GridCompTimerStop(GC, "TOTAL", _RC)

      !  All done
      !-----------

      _RETURN(_SUCCESS)

   contains

      ! rc added in MAPL3 (MAPL2's macros set the host's RC and returned from here
      ! only, so Run went on after a failure)
      subroutine UPDATE(NN, NAME, XX, rc)

         integer, intent(in) :: NN
         character(len=*), intent(in) :: NAME
         real, pointer :: XX(:, :, :)
         integer, intent(out) :: rc

         real, pointer, dimension(:, :, :) :: XX_PROD
         real, pointer, dimension(:, :, :) :: XX_LOSS
         real, pointer, dimension(:, :, :) :: OX_TEND
         real, pointer, dimension(:, :, :) :: H2O_TEND
         real :: TAU
         real :: VALUE
         real :: PCRIT
         real :: DELP
         integer :: I, J, L
         real :: TROPP_OFFSET, strat_frac, FRAC, TAU_LOCAL
         real, allocatable, dimension(:, :) :: PCRIT_LOCAL
         real, pointer, dimension(:, :) :: PCRIT_PTR
         integer :: status

         if (trim(NAME) == "H2O") then
            ! XX is the subscriber's Q from TRCHEM (get_chem_updated_q)
            _ASSERT(associated(XX), 'Q from TRCHEM is not associated')
         else
            call MAPL_StateGetPointer(INTERNAL, XX, NAME, _RC)
            _ASSERT(associated(XX), 'internal '//trim(NAME)//' is not allocated')
            call MAPL_GridCompGetResource(GC, trim(NAME) // '_FIXED_VALUE', VALUE, default=-1., _RC)
            if (VALUE >= 0.0) then
               XX = VALUE
               _RETURN(_SUCCESS)
            end if
         end if

         call MAPL_GridCompGetResource(GC, trim(NAME) // '_RELAXTIME', TAU, default=0.0, _RC)

         ! If there are multiple climYears, we are not allowing production and loss.
         ! -------------------------------------------------------------------------
         if (PCHEM_state%climYears > 1 .and. TAU <= 0.0) then
            if (MAPL_AM_I_ROOT()) then
               print *, trim(IAm) // ": Cannot run PCHEM in P & L mode with PCHEM_STATE%climYears > 1."
               print *, "            " // trim(NAME) // "_RELAXTIME has value ", TAU
            end if
            _FAIL('PCHEM cannot run in P & L mode ('//trim(NAME)//'_RELAXTIME <= 0) with pchem_clim_years > 1')
         end if

         call MAPL_StateGetPointer(EXPORT, XX_PROD, trim(NAME) // '_PROD', _RC)
         call MAPL_StateGetPointer(EXPORT, XX_LOSS, trim(NAME) // '_LOSS', _RC)

         if (TAU <= 0.0) then ! By convention this is the prod(index 1) and loss(index 2) case

            _ASSERT(trim(NAME)/="H2O", 'H2O needs H2O_RELAXTIME > 0 (P & L mode for H2O only through H2O_ProdLoss)')

            PROD1 = PCHEM_state%MNPL(:, :, NN, 1, 1) * FAC + PCHEM_state%MNPL(:, :, NN, 1, 2) * (1. - FAC)
            LOSS1 = PCHEM_state%MNPL(:, :, NN, 2, 1) * FAC + PCHEM_state%MNPL(:, :, NN, 2, 2) * (1. - FAC)

            do J = 1, JM
               do L = 1, NLEVS
                  call INTERP_NO_EXTRAP(PROD(:, L), LATS(:, J), PROD1(:, L), PCHEM_state%LATS)
                  call INTERP_NO_EXTRAP(LOSS(:, L), LATS(:, J), LOSS1(:, L), PCHEM_state%LATS)
               end do
               do I = 1, IM
                  call INTERP_NO_EXTRAP(PROD_INT(I, J, :), PL(I, J, :), PROD(I, :), PCHEM_state%LEVS)
                  call INTERP_NO_EXTRAP(LOSS_INT(I, J, :), PL(I, J, :), LOSS(I, :), PCHEM_state%LEVS)
               end do
            end do

            XX = (XX + DT * PROD_INT) / (1.0 + DT * LOSS_INT)

         else ! If the relaxation time is positive, relax to climatology.

            PROD1 = PCHEM_state%MNCV(:, :, NN, 1) * FAC + PCHEM_state%MNCV(:, :, NN, 2) * (1. - FAC)

            do J = 1, JM
               do L = 1, NLEVS
                  call INTERP_NO_EXTRAP(PROD(:, L), LATS(:, J), PROD1(:, L), PCHEM_state%LATS)
               end do
               do I = 1, IM
                  call INTERP_NO_EXTRAP(PROD_INT(I, J, :), PL(I, J, :), PROD(I, :), PCHEM_state%LEVS)
               end do
            end do

            if (trim(NAME) == "H2O") then
               if (LM == 72) then
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=5000., _RC)
               else
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=2000., _RC)
               end if
               DELP = MAX(DELP, 1.e-16) ! avoid division by zero
               if (DELP == 5000.0) then
                  ! Legacy Jason Configuration
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_PCRIT', PCRIT, default=20000., _RC)
                  allocate(WRK(IM, JM), _STAT)
                  where (TROPP == MAPL2_UNDEF)
                     WRK = PCRIT
                     elsewhere
                     WRK = TROPP
                  end where
                  WRK = MIN(WRK, PCRIT)
                  do L = 1, LM
                     LOSS_INT(:, :, L) = (1. / TAU) * MAX(MIN((WRK - PL(:, :, L)) / DELP, 1.0), 0.0)
                  end do
                  deallocate(WRK)
               else
                  ! -------------------------------------------------------------------
                  ! BRANCH 2: VECTORIZED COMPROMISE CONFIGURATION
                  ! Functions exactly like Branch 1 but uses custom PCRIT and DELP values.
                  ! -------------------------------------------------------------------
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_PCRIT', PCRIT, default=10000., _RC)
                  allocate(WRK(IM, JM), _STAT)
                  where (TROPP == MAPL2_UNDEF)
                     WRK = PCRIT
                     elsewhere
                     WRK = TROPP
                  end where
                  ! Enforce a hard physical upper pressure limit at 100 mb (10000.0 Pa)
                  WRK = MIN(WRK, PCRIT, 10000.0)
                  do L = 1, LM
                     LOSS_INT(:, :, L) = (1. / TAU) * MAX(MIN((WRK - PL(:, :, L)) / DELP, 1.0), 0.0)
                  end do
                  deallocate(WRK)
               end if
            elseif (trim(NAME) == "OX") then
               if (LM == 72) then
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=5000., _RC)
               else
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=2000., _RC)
               end if
               DELP = MAX(DELP, 1.e-16) ! avoid division by zero
               if (DELP == 5000.0) then
                  ! Legacy Jason Configuration
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_PCRIT', PCRIT, default=1.e+16, _RC)
                  LOSS_INT = (1. / TAU) * MAX(MIN((PCRIT - PL) / DELP, 1.0), 0.0)
               else
                  call MAPL_GridCompGetResource(GC, trim(NAME) // '_TROPP_OFFSET', TROPP_OFFSET, default=0.25, _RC)

                  allocate(PCRIT_LOCAL(IM, JM), _STAT)

                  ! 1. Vectorized boundary array setup using native 2D array syntax
                  where (TROPP == MAPL2_UNDEF)
                     PCRIT_LOCAL = 7500.0
                     elsewhere
                     PCRIT_LOCAL = MIN(25000.0, MAX(7500.0, TROPP * TROPP_OFFSET))
                  end where

                  call MAPL_StateGetPointer(EXPORT, PCRIT_PTR, trim(NAME) // "_PCRIT", _RC)
                  if (associated(PCRIT_PTR)) PCRIT_PTR = PCRIT_LOCAL

                  ! 2. Vectorized vertical loop level processing
                  ! Reuses your pre-existing horizontal index loop boundaries (I, J)
                  ! as array dimension bounds rather than explicit loop iterators.
                  do L = 1, LM
                     LOSS_INT(:, :, L) = (1.0 / MAX(43200.0, MIN(2592000.0, TAU * (PL(:, :, L) / 100.0)))) * &
                          (0.5 * (1.0 + tanh((PCRIT_LOCAL - PL(:, :, L)) / DELP))) + &
                          (1.0 / DT) * (1.0 - (0.5 * (1.0 + tanh((PCRIT_LOCAL - PL(:, :, L)) / DELP))))
                  end do

                  deallocate(PCRIT_LOCAL)
               end if
            else
               ! relaxed by TAU everywhere
               call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=5000., _RC)
               DELP = MAX(DELP, 1.e-16) ! avoid division by zero
               call MAPL_GridCompGetResource(GC, trim(NAME) // '_PCRIT', PCRIT, default=1.e+16, _RC)
               LOSS_INT = (1. / TAU) * MAX(MIN((PCRIT - PL) / DELP, 1.0), 0.0)
            end if

            PROD_INT = LOSS_INT * PROD_INT

            XX = (XX + DT * PROD_INT) / (1.0 + DT * LOSS_INT)

         end if

         if (associated(XX_PROD)) XX_PROD = PROD_INT
         if (associated(XX_LOSS)) XX_LOSS = -LOSS_INT * XX

         if (trim(NAME) == 'OX') then
            call MAPL_StateGetPointer(EXPORT, OX_TEND, 'OX_TEND', _RC)
            if (associated(OX_TEND)) OX_TEND = (PROD_INT - LOSS_INT * XX)
         end if

         if (trim(NAME) == 'H2O') then
            call MAPL_StateGetPointer(EXPORT, H2O_TEND, 'H2O_TEND', _RC)
            if (associated(H2O_TEND)) H2O_TEND = (PROD_INT - LOSS_INT * XX)
         end if

         _RETURN(_SUCCESS)
      end subroutine UPDATE

      ! rc added in MAPL3, as for UPDATE
      subroutine UPDATE_H2O_PL(NAME, XX, rc)

         character(len=*), intent(in) :: NAME
         real, pointer :: XX(:, :, :)
         integer, intent(out) :: rc

         real, pointer, dimension(:, :, :) :: XX_PROD
         real, pointer, dimension(:, :, :) :: XX_LOSS
         real, pointer, dimension(:, :, :) :: OX_TEND
         real, pointer, dimension(:, :, :) :: H2O_TEND
         real :: TAU
         real :: VALUE
         real :: PCRIT
         real :: DELP
         integer :: I, J, L
         real :: TROPP_OFFSET
         real, allocatable, dimension(:, :) :: PCRIT_LOCAL, DELP_LOCAL
         real, pointer, dimension(:, :) :: PCRIT_PTR
         integer :: status

         ! XX is the subscriber's Q from TRCHEM (get_chem_updated_q)
         _ASSERT(associated(XX), 'Q from TRCHEM is not associated')

         call MAPL_GridCompGetResource(GC, trim(NAME) // '_RELAXTIME', TAU, default=0.0, _RC)

         call MAPL_StateGetPointer(EXPORT, XX_PROD, trim(NAME) // '_PROD', _RC)
         call MAPL_StateGetPointer(EXPORT, XX_LOSS, trim(NAME) // '_LOSS', _RC)

         PROD1 = PCHEM_state%H2OprRate(:, :, 1) * FAC + PCHEM_state%H2OprRate(:, :, 2) * (1. - FAC)
         LOSS1 = PCHEM_state%H2OlsRate(:, :, 1) * FAC + PCHEM_state%H2OlsRate(:, :, 2) * (1. - FAC)

         do J = 1, JM
            do L = 1, NLEVS
               call INTERP_NO_EXTRAP(PROD(:, L), LATS(:, J), PROD1(:, L), PCHEM_state%LATS)
               call INTERP_NO_EXTRAP(LOSS(:, L), LATS(:, J), LOSS1(:, L), PCHEM_state%LATS)
            end do
            do I = 1, IM
               call INTERP_NO_EXTRAP(PROD_INT(I, J, :), PL(I, J, :), PROD(I, :), PCHEM_state%LEVS)
               call INTERP_NO_EXTRAP(LOSS_INT(I, J, :), PL(I, J, :), LOSS(I, :), PCHEM_state%LEVS)
            end do
         end do

         if (LM == 72) then
            call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=5000., _RC)
            call MAPL_GridCompGetResource(GC, trim(NAME) // '_PCRIT', PCRIT, default=20000., _RC)
         else
            call MAPL_GridCompGetResource(GC, trim(NAME) // '_DELP', DELP, default=2000., _RC)
            call MAPL_GridCompGetResource(GC, trim(NAME) // '_PCRIT', PCRIT, default=10000., _RC)
         end if
         DELP = MAX(DELP, 1.e-16) ! avoid division by zero
         ! Allocate working array for tropopause pressure
         allocate(WRK(IM, JM), _STAT)
         ! Set tropopause pressure, using PCRIT where undefined
         where (TROPP == MAPL2_UNDEF)
            WRK = PCRIT
            elsewhere
            WRK = TROPP
         end where
         if (DELP /= 5000.0) then
            ! Enforce hard physical upper pressure limit at 100 mb (10000.0 Pa)
            WRK = MIN(WRK, PCRIT, 10000.0)
         end if
         ! Optional: Export the effective critical pressure for diagnostics
         call MAPL_StateGetPointer(EXPORT, PCRIT_PTR, trim(NAME) // "_PCRIT", _RC)
         if (associated(PCRIT_PTR)) PCRIT_PTR = WRK
         ! ============================================================
         ! Create smooth vertical transition factor
         ! 0 = above tropopause (stratosphere)
         ! 1 = below tropopause (troposphere)
         ! ============================================================
         do L = 1, LM
            LOSS_SWV(:, :, L) = MAX(MIN((WRK - PL(:, :, L)) / DELP, 1.0), 0.0)
         end do
         ! Apply transition to production and loss rates
         PROD_INT = LOSS_SWV * PROD_INT
         LOSS_INT = LOSS_SWV * LOSS_INT
         ! Time integration
         XX = (XX + DT * PROD_INT) / (1.0 + LOSS_INT * DT)
         deallocate(WRK)

         if (associated(XX_PROD)) XX_PROD = PROD_INT
         if (associated(XX_LOSS)) XX_LOSS = -LOSS_INT * XX

         if (trim(NAME) == 'H2O') then
            call MAPL_StateGetPointer(EXPORT, H2O_TEND, 'H2O_TEND', _RC)
            if (associated(H2O_TEND)) H2O_TEND = (PROD_INT - LOSS_INT * XX)
         end if

         _RETURN(_SUCCESS)
      end subroutine UPDATE_H2O_PL

   end subroutine Run

   !BOP

   ! !IROUTINE: AINC_UPDATE -- Update OX with analysis increment

   ! !INTERFACE:

   subroutine AINC_UPDATE(GC, IMPORT, EXPORT, CLOCK, RC)

      ! !ARGUMENTS:

      type(ESMF_GridComp) :: GC ! Gridded component
      type(ESMF_State) :: IMPORT ! Import state
      type(ESMF_State) :: EXPORT ! Export state
      type(ESMF_Clock) :: CLOCK ! The clock
      integer, intent(out) :: RC ! Error code:

      ! ! DESCRIPTION: This RUN method simply updates OX with the analysis increment.

      !EOP

      ! ErrLog Variables

      character(len=ESMF_MAXSTR) :: IAm
      integer :: STATUS
      character(len=ESMF_MAXSTR) :: COMP_NAME

      ! Local derived type aliases

      type(ESMF_State) :: INTERNAL
      type(T_Pchem_STATE), pointer :: PCHEM_state
      type(ESMF_TimeInterval) :: DELT
      real, allocatable, dimension(:, :) :: LONS
      real, allocatable, dimension(:, :) :: LATS
      real, allocatable, dimension(:, :) :: ZTH, SLR, ZTHN

      real, parameter :: czaLimit = 1.0e-5
      integer :: IM, JM, LM
      integer :: L, SUNFLAG
      real, allocatable, dimension(:, :, :) :: PL
      real, allocatable, dimension(:, :, :) :: ro3ox

      real, pointer, dimension(:, :, :) :: PLE
      real, pointer, dimension(:, :, :) :: do3
      real, pointer, dimension(:, :, :) :: OX

      type(ESMF_Grid) :: grid

      ! Get the target components name and set-up traceback handle.
      ! -----------------------------------------------------------

      IAm = "AINC_UPDATE"
      call ESMF_GridCompGet(GC, NAME=COMP_NAME, _RC)
      IAm = trim(COMP_NAME) // IAm

      if (MAPL_AM_I_ROOT()) then
         print *, 'Now running ', trim(IAm)
      end if

      ! Retrieve the pointer to the private state (for the orbit)
      !----------------------------------------------------------

      _GET_NAMED_PRIVATE_STATE(GC, T_Pchem_STATE, PRIVATE_STATE, PCHEM_state)

      ! Local aliases to the state, grid, and configuration
      ! ---------------------------------------------------

      !  call MAPL_GridCompTimerStart(GC, "TOTAL", _RC)

      ! Get parameters from generic state.
      !-----------------------------------

      call MAPL_GridCompGet(GC, num_levels=LM, grid=grid, _RC)
      call MAPL_GridGet(grid, IM=IM, JM=JM, _RC)
      call MAPL_GridGetCoordinates(grid, longitudes=LONS, latitudes=LATS, _RC)
      call MAPL_GridCompGetInternalState(GC, INTERNAL, _RC)

      call ESMF_ClockGet(CLOCK, TIMESTEP=DELT, _RC)

      ! **********************************************************************
      ! ****               Get Pointers to BKG Import Data                ****
      ! **********************************************************************
#if 0
      if ( MAPL_AM_I_ROOT() ) then
         call ESMF_StatePrint(IMPORT)
      end if
#endif

      call MAPL_GridCompGetResource(GC, 'SUN_FLAG', SUNFLAG, default=0, _RC)

      !   Get pointers to import variables
      !   --------------------------------
      call MAPL_StateGetPointer(IMPORT, do3, 'O3AINC', _RC)
      call MAPL_StateGetPointer(IMPORT, PLE, 'PLE', _RC)

      !   Get pointers to internal variables
      !   ----------------------------------
      call MAPL_StateGetPointer(INTERNAL, OX, 'OX', _RC)

      allocate(ro3ox(IM, JM, LM), _STAT)
      allocate(PL(IM, JM, LM), _STAT)

      allocate(ZTH(IM, JM), _STAT)
      allocate(ZTHN(IM, JM), _STAT)
      allocate(SLR(IM, JM), _STAT)

      call MAPL_SunGetInsolation(LONS, LATS, &
           PCHEM_state%orbit, ZTH, SLR, &
      !                              INTV  = DELT,    &
           CLOCK=CLOCK, &
      !                              TIME  = SUNFLAG, &
      !                              ZTHN = ZTHN,     &
           _RC)

      ZTH = MAX(ZTH, 0.0)
      ro3ox = 1.0
      ! PLE is 1-based here (MAPL3 edge pointer), so this is the mid-layer pressure.
      ! MAPL2's PLE was 0-based (0:LM), so the same line read past its end.
      ! TODO: issue to file for the MAPL2 out-of-bounds read (mapl3-porting-notes.md)
      PL = 0.5 * (PLE(:, :, 1:LM) + PLE(:, :, 2:LM + 1))
      do L = 1, LM
         where (PL(:, :, L) < 100.0 .and. ZTH > czaLimit)
            ro3ox(:, :, L) = exp(-1.5 * (log10(0.01 * PL(:, :, L)))**2)
         end where
      end do
      deallocate(SLR)
      deallocate(ZTHN)
      deallocate(ZTH)
      deallocate(PL)

      OX = MAX(0.0, OX * ro3ox * 1.0e6 + do3) ! update o3
      OX = OX * 1.0e-6 / ro3ox ! convert updated o3 to ox

      deallocate(ro3ox)

      _RETURN(_SUCCESS)
   end subroutine AINC_UPDATE

   ! Q from the TRCHEM service bundle, or null if no subscriber put it there. The
   ! bundle holds the subscribers' own fields (MAPL puts it in both states), and those
   ! fields carry MAPL-generated names, so Q is found by its standard name, as
   ! FVdycoreCubed's get_short_name does for TRADV.
   ! The services listed under KEY (a YAML sequence of service names); empty if the
   ! key is absent
   function get_services(hconfig, key, rc) result(services)
      type(StringVector) :: services
      type(ESMF_HConfig), intent(in) :: hconfig
      character(*), intent(in) :: key
      integer, intent(out) :: rc

      integer :: status
      logical :: is_defined

      is_defined = ESMF_HConfigIsDefined(hconfig, keyString=key, _RC)
      if (is_defined) then
         services = MAPL_HConfigAsStringVector(hconfig, keystring=key, _RC)
      end if

      _RETURN(_SUCCESS)
   end function get_services

   ! Adds the internal NAME to the subscription list of each service in SERVICES
   ! (<X>_SERVICES); a name listed twice is subscribed once. Fails on a name that
   ! is not one of the four services (MAPL2 ignored unknown friendly names, but
   ! these are MAPL3 service names, so an unknown one is a configuration error).
   ! See mapl3-friendlies-to-services.md.
   subroutine add_services(name, services, advected, diffused, convected, analyzed, rc)
      character(*), intent(in) :: name
      type(StringVector), intent(in) :: services
      type(StringVector), intent(inout) :: advected ! TRADV
      type(StringVector), intent(inout) :: diffused ! TRDIFF
      type(StringVector), intent(inout) :: convected ! MTR
      type(StringVector), intent(inout) :: analyzed ! TRANA
      integer, intent(out) :: rc

      integer :: i

      do i = 1, services%size()
         select case (services%of(i))
         case ('TRADV')
            call push_unique(advected, name)
         case ('TRDIFF')
            call push_unique(diffused, name)
         case ('MTR')
            call push_unique(convected, name)
         case ('TRANA')
            call push_unique(analyzed, name)
         case default
            _FAIL(name // '_SERVICES: unknown service ' // services%of(i) // ' (expected TRADV, TRDIFF, MTR or TRANA)')
         end select
      end do

      _RETURN(_SUCCESS)

   contains

      subroutine push_unique(items, item)
         type(StringVector), intent(inout) :: items
         character(*), intent(in) :: item

         if (.not. contains_item(items, item)) call items%push_back(item)
      end subroutine push_unique

   end subroutine add_services

   ! Whether ITEMS holds ITEM
   logical function contains_item(items, item)
      type(StringVector), intent(in) :: items
      character(*), intent(in) :: item

      integer :: i

      contains_item = .false.
      do i = 1, items%size()
         if (items%of(i) == item) then
            contains_item = .true.
            return
         end if
      end do
   end function contains_item

   ! Subscribes the internals in ITEMS to the service SHORT_NAME (one service import,
   ! as Moist); nothing if ITEMS is empty
   subroutine add_service_import(gc, short_name, standard_name, items, rc)
      type(ESMF_GridComp), intent(inout) :: gc
      character(*), intent(in) :: short_name
      character(*), intent(in) :: standard_name
      type(StringVector), intent(in) :: items
      integer, intent(out) :: rc

      integer :: status

      if (items%size() > 0) then
         call MAPL_GridCompAddSpec(gc, &
              state_intent=ESMF_STATEINTENT_IMPORT, &
              short_name=short_name, &
              standard_name=standard_name, &
              itemtype=MAPL_STATEITEM_SERVICE, &
              service_items=items, _RC)
      end if

      _RETURN(_SUCCESS)
   end subroutine add_service_import

   subroutine get_chem_updated_q(import, export, q, rc)
      type(ESMF_State), intent(inout) :: import
      type(ESMF_State), intent(inout) :: export
      real, pointer, intent(out) :: q(:, :, :)
      integer, intent(out) :: rc

      type(ESMF_FieldBundle) :: bundle, bundle_import
      type(ESMF_Field) :: field
      character(len=:), allocatable :: standard_name
      logical :: same_data
      integer :: n, field_count, status

      q => null()

      call ESMF_StateGet(export, 'TRCHEM', bundle, _RC)
      call ESMF_StateGet(import, 'TRCHEM', bundle_import, _RC)
      same_data = MAPL_FieldBundleSameData(bundle_import, bundle, _RC)
      _ASSERT(same_data, 'TRCHEM bundles in import and export do not point to the same data')

      call ESMF_FieldBundleGet(bundle, fieldCount=field_count, _RC)
      do n = 1, field_count
         call ESMF_FieldBundleGet(bundle, fieldIndex=n, field=field, _RC)
         call MAPL_FieldGet(field, standard_name=standard_name, _RC)
         if (trim(standard_name) /= 'specific_humidity') cycle
         _ASSERT(.not. associated(q), 'TRCHEM holds more than one specific_humidity field')
         call ESMF_FieldGet(field, localDe=0, farrayPtr=q, _RC)
      end do

      _RETURN(_SUCCESS)
   end subroutine get_chem_updated_q

   subroutine INTERP_NO_EXTRAP(OY, OX, IY, IX)

      !   A variation of INTERP_LIN_1111_1 from MAPL_InterpMod.F90
      !   in which the interpolation is not allowed to extrapolate.
      !   ASSUMPTION: Values in IX are INCREASING (MAPL assumes this too)

      real, intent(out) :: OY(:)
      real, intent(in) :: OX(:)
      real, intent(in) :: IY(:)
      real, intent(in) :: IX(:)

      integer :: max_index

      max_index = size(IX)

      call MAPL_INTERP(OY, OX, IY, IX)

      where (OX < IX(1))
         OY = IY(1)
      end where

      where (OX > IX(max_index))
         OY = IY(max_index)
      end where

      return
   end subroutine INTERP_NO_EXTRAP

end module GEOS_PChemGridCompMod

subroutine PChem_SetServices(gc, rc)
   use ESMF
   use GEOS_PChemGridCompMod, only: mySetServices => SetServices
   type(ESMF_GridComp) :: gc
   integer, intent(out) :: rc
   call mySetServices(gc, rc=rc)
end subroutine PChem_SetServices
