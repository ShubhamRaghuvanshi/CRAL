0a1,2
> 
> 
68a71
>   
94c97
<   logical::tracer  =.false.                       ! Tracer particles activated
---
>   !logical::tracer  =.false.                       ! Tracer particles activated
152c155
<   real(dp)::n_sink = -1                           ! Sink particle density threshold in H/cc
---
> !  real(dp)::n_sink = -1                           ! Sink particle density threshold in H/cc
162,163c165,166
<   real(dp)::del_star=200                          ! Minimum overdensity to define ISM
<   real(dp)::eta_sn =0                             ! Supernova mass fraction
---
>   real(dp)::del_star=0                          ! Minimum overdensity to define ISM
>   real(dp)::eta_sn =0.                            ! Supernova mass fraction
182c185
<   real(dp)::ind_rsink=4                           ! Number of cells defining the radius of the sphere where AGN feedback is active
---
> !  real(dp)::ind_rsink=4                           ! Number of cells defining the radius of the sphere where AGN feedback is active
201,202d203
<   logical ::smbh=.false.
<   logical ::agn=.false.
364c365
<   character(len=10)::feedback_model='thermal'     ! 'mechanical', 'agertz', 'mom2', 'kinetic'
---
>   character(len=10)::feedback_model=''     ! 'mechanical', 'agertz', 'mom2', 'kinetic'
386c387
<   logical::sf_lmax=.false.                        ! Form stars only on maximum allowed level
---
>   logical::sf_lmax=.true.                        ! Form stars only on maximum allowed level
429a431,509
>   !tracer   
>   !tracer_params 
>   logical::MC_tracer = .false. ! Tracer using Monte Carlo
>   !tracer_params
>   logical::tracer  =.false.   ! Tracer particles activated
>   !tracer 
> 
>   !sinktest 
> #ifdef SINKTEST 
>   !run_params
>   logical::read_ic_sink=.false. !Read init_sink if available
>   logical::sinkprops=.false.  ! Write sink properties at each coarse step
>   !run_params
> 
>   !movie_params
>   integer::follow_sink=0   !Id of the sink to follow throughout the simulation
>   !movie_params
> 
>   !sink_params
>   logical ::agn=.false.
>   logical ::smbh=.false.
>   logical ::sink_AGN=.false.  ! Activate AGN feedback on sink particles
>   logical ::bondi=.true.      ! Activate Bondi accretion onto sink particle
>   logical ::drag=.false.      ! Activate drag force
>   logical ::spin_bh=.false.
>   logical ::force_exact_mseed=.false. ! Enforce Mass Criterion (MT)
>   logical ::bhspinmerge=.false.
>   logical ::vrel_merge=.false.
>   logical ::random_jet=.false.
>   logical ::mad_jet=.false.
>   logical ::selfgrav=.false.
>   real(dp)::Mseed  =1.0d5     ! Mass of the initial sink particle in solar mass
>   real(dp)::n_sink = -1       ! Sink particle density threshold in H/cc
>   real(dp)::eAGN_K =1d0       ! AGN energy efficiency in Radio mode
>   real(dp)::eAGN_T =0.15d0    ! AGN energy efficiency in Quasar mode
>   real(dp)::X_floor=1.0d-2    ! radio/quasar floor
>   real(dp)::boost_acc=2.0d0   ! Boost power factor for the accretion rate
>   real(dp)::boost_drag=2.0d0  ! Boost power factor for drag force
>   real(dp)::T2maxAGN=1d10     ! Maximum temperature allowed after AGN energy input
>   real(dp)::TAGN   =0.0d0     ! AGN temperature floor for energy release in Quasar mode
>   real(dp)::mloadAGN=1d2      ! Mass loading factor of the jet
>   real(dp)::f_bondi=1d0       ! Fraction of the Bondi rate
>   real(dp)::ind_rsink=4       ! Number of cells defining the radius of the sphere where AGN feedback is active
>   real(dp)::rAGN   =1.2D0     ! AGN superbubble radius in kpc
>   real(dp)::r_gal  =1.0d2     ! SMBH sphere radius of influence in kpc
>   real(dp)::rmerge=1.0d0      ! Number of dx_min to allow for BH coalescence
>   real(dp)::sigmav_max=10d15  ! Maximum relative velocity in the Bondi accretion rate in kpc
>   real(dp)::star_ratio_floor=0.25d0
>   logical ::drag_part = .false. !activate the friction from stars/DM (HP)
>   integer ::df_ncells=4     ! number of cells for DF 
>   real(dp)::d_boost=1       ! Density for boost Booth and Schaye (HP)
>   logical ::no_accretion=.false. ! with grow_jeans=.false. remove BH accretion (HP)
>   logical ::fix_smbh_position=.false.         ! Allows the sink particle to be fixed relative to the box
>   logical ::eddington_limit=.true.           ! Switch for Eddington limit for the smbh case
>   real(dp)::jetfrac=0.0d0     ! Fraction of accreted mass before releasing jet AGN energy
>   logical ::maximum_accretion=.false.  !Accrete all gas within the BH's accretion region. 
>   logical ::finestep_AGN=.false.  !Activate AGN feedback on the fine timestep. needs sink_AGN=.true.
>   logical::point_mass_sink=.false.          ! deposit the mass on central sink for gravity 
>   logical::output_finestep_sink=.false.     !write finestep sink information
>   logical ::accrete_momentum=.false.           ! Whether the BH accretes momentum or not
>   integer::ir_cloud=4                        ! Radius of cloud region in unit of grid spacing (i.e. the ACCRETION RADIUS)
>   !sink_params
> 
>   real(dp)::f_ekAGN=1.0D0     ! AGN kinetic energy fraction (only between 0 and 1)
>   real(dp)::maxspin=0.998_dp  ! Maximum spin amplitude
>   logical ::force_accretion=.false. ! Enforce Eddington-capped accretion (MT)
> 
> #endif 
>   !sinktest 
> 
> !  real(dp)::del_jeans=0.d0    ! Gas density contrast to trigger Jeans-based refinement criterion
> !  real(dp)::dens_jeans=0.d0   ! Gas density threshold trigger Jeans-based refinement criterion
> !  real(dp)::zdmax=-1d0        ! Maximum allowed dust ratio
> !  logical ::dust=.false.
> !  logical ::metal_gasonly=.false.  ! Only count gas-phase metals for cooling
> !  character(LEN=20)::sticking_coef='chaabouni'
> !  logical ::sn_IC=.false.     ! Allow SN from initial stars (MT: only with dice)
> 
> 
