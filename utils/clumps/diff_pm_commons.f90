8a9,10
>   !sinktest 
> #ifdef SINKTEST 
10,20c12,16
<   real(dp),allocatable,dimension(:)    ::msink,xmsink
<   real(dp),allocatable,dimension(:)    ::msink_new,msink_all
<   real(dp),allocatable,dimension(:)    ::msmbh,msmbh_new,msmbh_all
<   real(dp),allocatable,dimension(:)    ::oksink_new,oksink_all
<   real(dp),allocatable,dimension(:)    ::tsink,tsink_new,tsink_all
<   real(dp),allocatable,dimension(:)    ::dMsink_overdt,dMBHoverdt
<   real(dp),allocatable,dimension(:)    ::dMsmbh_overdt,dMBHoverdt_smbh
<   real(dp),allocatable,dimension(:)    ::rho_gas,volume_gas,eps_sink,c2sink
<   real(dp),allocatable,dimension(:,:)  ::vel_gas
<   real(dp),allocatable,dimension(:)    ::delta_mass,delta_mass_new,delta_mass_all
<   real(dp),allocatable,dimension(:)    ::wden,weth,wvol,wdiv,wden_new,weth_new,wvol_new,wdiv_new
---
>   real(dp), allocatable, dimension(:) :: msink, r2sink, v2sink, c2sink, oksink_new, oksink_all, tsink
>   real(dp), allocatable, dimension(:) :: msink_new, msink_all, r2k, v2sink_new, c2sink_new, tsink_new, tsink_all
>   real(dp), allocatable, dimension(:) :: v2sink_all, c2sink_all
>   real(dp), allocatable, dimension(:) :: dMBHoverdt, dMEdoverdt, wdens, wvol, wc2
>   real(dp), allocatable, dimension(:) :: wdens_new, wvol_new, wc2_new, total_volume
22a19
>   real(dp), allocatable, dimension(:,:) :: dvsink
26c23
<   real(dp),allocatable,dimension(:,:)  ::lsink,lsink_new,lsink_all
---
>   real(dp), allocatable, dimension(:,:) :: acc_mom,acc_mom_all
28c25,36
<   real(dp),allocatable,dimension(:,:)  ::weighted_density,weighted_volume,weighted_ethermal,weighted_divergence
---
>   real(dp),allocatable,dimension(:)    ::graddescent_over_dt
>   real(dp),allocatable,dimension(:,:)  ::xsink_graddescent
>   real(dp), allocatable, dimension(:,:) :: weighted_density, weighted_volume, weighted_c2
>   real(dp), allocatable, dimension(:,:) :: jsink, jsink_new, jsink_all
>   real(dp), allocatable, dimension(:) :: dMBH_coarse, dMEd_coarse, dMsmbh, dMBH_coarse_new
>   real(dp), allocatable, dimension(:) :: dMEd_coarse_new, dMsmbh_new, dMBH_coarse_all, dMEd_coarse_all, dMsmbh_all
>   real(dp), allocatable, dimension(:) :: Esave, Esave_new, Esave_all, Efeed, Efeed_new, Efeed_all
>   ! AGNRT
>   real(dp),allocatable,dimension(:)::LAGN_coarse
>   real(dp),allocatable,dimension(:)::dMeff_coarse, dMeff_coarse_new, dMeff_coarse_all
>   real(dp),allocatable,dimension(:,:)::lumfrac_AGN
>   !/AGNRT
29a38,43
>   real(dp), allocatable, dimension(:,:,:) :: sink_stat, sink_stat_all
>   real(dp), allocatable, dimension(:) :: c_avgptr, v_avgptr, d_avgptr
>   real(dp), allocatable, dimension(:) :: spinmag, spinmag_new, spinmag_all
>   real(dp), allocatable, dimension(:,:) :: bhspin, bhspin_new, bhspin_all
>   real(dp), allocatable, dimension(:) :: eps_sink
>   real(dp), allocatable, dimension(:) :: rg_scale    ! Gravitational scale radius of the black hole
31,34c45
<   real(dp),allocatable,dimension(:)    ::msum_overlap
<   integer,allocatable,dimension(:)     ::idsink,idsink_new,idsink_old,idsink_all
<   logical,allocatable,dimension(:)     ::ok_blast_agn,ok_blast_agn_all
<   logical,allocatable,dimension(:)     ::direct_force_sink
---
>   integer, allocatable, dimension(:) :: idsink, idsink_new, idsink_all
36,37c47,72
<   integer,allocatable,dimension(:)     ::idsink_sort
<   integer::ncloud_sink,ncloud_sink_massive
---
>   integer , allocatable, dimension(:) :: levelsink,levelsink_all
>   !Direct force sink
>   logical,allocatable,dimension(:)     ::direct_force_sink
>   real(dp),allocatable,dimension(:)    ::msum_overlap
> 
>   ! Particles dynamical friction (HP)
>   real(dp), allocatable, dimension(:,:,:) :: v_background, vrel_sink
>   integer , allocatable, dimension(:,:) :: n_background
>   real(dp), allocatable, dimension(:,:) :: m_background, vrel_sink_norm
>   real(dp), allocatable, dimension(:,:) :: mass_lowspeed_background, fact_fast_background
>   real(dp), allocatable, dimension(:,:,:) :: v_DFnew, v_DFall
>   real(dp), allocatable, dimension(:,:,:,:) :: v_DF, v_DFnew_all
>   real(dp), allocatable, dimension(:,:) :: mass_DFnew, mass_DFall
>   real(dp), allocatable, dimension(:,:) :: fact_fastnew, fact_fastall
>   real(dp), allocatable, dimension(:,:) :: mass_lowspeednew, mass_lowspeedall
>   integer , allocatable, dimension(:,:) :: n_partnew, n_partall
>   integer , allocatable, dimension(:, :, :) :: n_part, n_partnew_all
>   real(dp), allocatable, dimension(:,:,:) :: mass_DF, fact_fast, mass_lowspeed
>   real(dp), allocatable, dimension(:,:,:) :: mass_DFnew_all
>   real(dp), allocatable, dimension(:,:,:) :: mass_lowspeednew_all, fact_fastnew_all
>   real(dp), allocatable, dimension(:) :: most_massive_sink
>   integer , allocatable, dimension(:) :: sink_cell
>   integer::ncloud_sink,ncloud_sink_massive                       !Number of cloud particles
>   integer::drag_level=0
>   integer::drag_level_all=0
>   !/Particles dynamical friction (HP)
39d73
<   integer::sinkint_level=0         ! maximum level currently active is where the global sink variables are updated
40a75,110
> #endif 
>   !sinktest 
> 
>   ! Sink particle related arrays
>   !real(dp),allocatable,dimension(:)    ::msink,xmsink
>   !real(dp),allocatable,dimension(:)    ::msink_new,msink_all
>   !real(dp),allocatable,dimension(:)    ::msmbh,msmbh_new,msmbh_all
>   !real(dp),allocatable,dimension(:)    ::oksink_new,oksink_all
>   !real(dp),allocatable,dimension(:)    ::tsink,tsink_new,tsink_all
>   !real(dp),allocatable,dimension(:)    ::dMsink_overdt,dMBHoverdt
>   !real(dp),allocatable,dimension(:)    ::dMsmbh_overdt,dMBHoverdt_smbh
>   !real(dp),allocatable,dimension(:)    ::rho_gas,volume_gas,eps_sink,c2sink
>   !real(dp),allocatable,dimension(:,:)  ::vel_gas
>   !real(dp),allocatable,dimension(:)    ::delta_mass,delta_mass_new,delta_mass_all
>   !real(dp),allocatable,dimension(:)    ::weth
>   !real(dp),allocatable,dimension(:)    ::wden,wvol,wdiv,wden_new,weth_new,wvol_new,wdiv_new
>   !real(dp),allocatable,dimension(:,:)  ::wmom,wmom_new
>   !real(dp),allocatable,dimension(:,:)  ::vsink,vsink_new,vsink_all
>   !real(dp),allocatable,dimension(:,:)  ::fsink,fsink_new,fsink_all
>   !real(dp),allocatable,dimension(:,:,:)::vsnew,vsold
>   !real(dp),allocatable,dimension(:,:,:)::fsink_partial,sink_jump
>   !real(dp),allocatable,dimension(:,:)  ::lsink,lsink_new,lsink_all
>   !real(dp),allocatable,dimension(:,:)  ::xsink,xsink_new,xsink_all
>   !real(dp),allocatable,dimension(:,:)  ::weighted_density,weighted_volume,weighted_ethermal,weighted_divergence
>   !real(dp),allocatable,dimension(:,:,:)::weighted_momentum
>   !real(dp),allocatable,dimension(:)    ::rho_sink_tff
>   !real(dp),allocatable,dimension(:)    ::msum_overlap
>   !integer,allocatable,dimension(:)     ::idsink,idsink_new,idsink_old,idsink_all
>   !logical,allocatable,dimension(:)     ::ok_blast_agn,ok_blast_agn_all
>   !logical,allocatable,dimension(:)     ::direct_force_sink
>   !logical,allocatable,dimension(:)     ::new_born,new_born_all,new_born_new
>   !integer,allocatable,dimension(:)     ::idsink_sort
>   !integer::ncloud_sink,ncloud_sink_massive
>   !integer::nindsink=0
>   !integer::sinkint_level=0         ! maximum level currently active is where the global sink variables are updated
>   !real(dp)::ssoft                  ! sink softening lenght in code units
68a139,154
>   !tracer 
> #ifdef MC_tracer
>   integer,  allocatable, dimension(:)   :: tmpp    ! Working array
>   integer,  allocatable, dimension(:)   :: itmpp    ! Working array
>   integer,  allocatable, dimension(:)   :: move_flag ! Move flag (for particles), >0 means don't move!
>   integer,  allocatable, dimension(:)   :: partp    ! Particle parent (for tracers only)
>   integer, dimension(IRandNumSize) :: tracer_seed = -1
> #endif 
>   !tracer    
> 
>   !sd 
>   !real(dp),allocatable,dimension(:)  ::st_n_tp  ! Gas density at birth epoch         !SD
>   !real(dp),allocatable,dimension(:)  ::st_n_sn  ! Gas density at SN epoch            !SD
>   !real(dp),allocatable,dimension(:)  ::st_e_sn  ! SN energy injected                 !SD
>   !sd 
> 
78a165,167
>   integer(1),parameter :: TAG_STAR_ACTIVE=1
>   integer(1),parameter :: TAG_CLOUD_CENTRAL=1
> 
134a224,248
>   !sinktest 
>   elemental logical pure function is_central_cloud(typep)
>     type(part_t), intent(in) :: typep
>     is_central_cloud = (typep%family == FAM_CLOUD) .and. (typep%tag == TAG_CLOUD_CENTRAL)
>   end function is_central_cloud
>   !sinktest 
> 
>   !tracer 
> !#ifdef MC_tracer
>   elemental logical pure function is_star_tracer(typep)
>     type(part_t), intent(in) :: typep
>     is_star_tracer = typep%family == FAM_TRACER_STAR
>   end function is_star_tracer
> 
>   elemental logical pure function is_cloud_tracer(typep)
>     type(part_t), intent(in) :: typep
>     is_cloud_tracer = typep%family == FAM_TRACER_CLOUD
>   end function is_cloud_tracer
> 
>   elemental logical pure function is_gas_tracer(typep)
>     type(part_t), intent(in) :: typep
>     is_gas_tracer = typep%family == FAM_TRACER_GAS
>   end function is_gas_tracer
> !#endif   
>   !tracer   
159a274,314
>   !tracer 
> #ifdef MC_tracer
>   function props2type(idpii, tpii, mpii)
>     use amr_commons
>     use pm_parameters, only : part_t
> 
>     ! Converts from "old" ramses to "new" ramses
>     !
>     ! Here's the match, add yours here for backward compatibility purposes
>     ! DM     tpii == 0
>     ! stars  tpii != 0 and idpii > 0
>     ! sinks  tpii != 0 and idpii < 0
>     !
>     ! This is mostly for support of GRAFFIC I/O.
>     ! The reason we use idpii instead of idp is to prevent name clashes
>     real(dp), intent(in) :: tpii, mpii
>     integer, intent(in)  :: idpii
> 
>     type(part_t) :: props2type
> 
>     props2type%tag = 0
>     if (tpii == 0) then
>        if (idpii > 0) then
>           props2type%family = FAM_DM
>        else if (idpii < 0) then
>           props2type%family = FAM_CLOUD
>        end if
>     else if (idpii > 0) then
>        props2type%family = FAM_STAR
>        props2type%tag = 0
>     else if (idpii < 0) then
>        props2type%family = FAM_STAR
>        props2type%tag = TAG_STAR_ACTIVE
>     else if (mpii == 0) then
>        props2type%family = FAM_TRACER_GAS
>     end if
> 
>   end function props2type
> 
> #else 
>   !tracer 
188a344,345
> #endif 
> 
