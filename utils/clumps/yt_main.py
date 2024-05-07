import yt_funcs

'''
snapshot_1 = "/u/sraghu/Aniket_filedump/sim_aniket/output_00002"
snapshot_2 = "/u/sraghu/sim/SHUB/b256/SN/output_00002"
yt_funcs.give_diffsq(snapshot_1, snapshot_2)
'''
'''
import matplotlib.pyplot as plt

simdir_1="/u/sraghu/sim/SHUB/b256/smbhstar"
simdir_2="/u/sraghu/sim/SHUB/b256/smbhSN"
simdir_3="/u/sraghu/sim/SHUB/b256/agnstar"
simdir_4="/u/sraghu/sim/SHUB/b256/agnSN"

simdir_arr = [simdir_1, simdir_2, simdir_3, simdir_4]
simtyp_arr = ["star+sink", "star+SN+sink", "star+sink+AGN", "star+SN+sink+AGN"]
cbar = ['m', 'r', 'g', 'b', 'y', 'm', 'c', 'k']
isim=0

for simdir in simdir_arr :
  z_arr   = []
  vol_arr = []
  outnum_arr = [2,3,4,5,6,7,8,9,10] 
  t_frac = 1.0  


  for outnum in outnum_arr :
    boxlen=6.774170059
    #boxlen=7.17354732491639
    z_vol = yt_funcs.volumefrac(simdir, outnum, boxlen, t_frac)
    z = z_vol[0]
    vol = z_vol[1]
    print(z, vol)
    z_arr.append(z)
    vol_arr.append(vol)
  plt.plot(z_arr, vol_arr, color=cbar[isim],marker='o', linestyle='-', label=simtyp_arr[isim])
  isim = isim + 1
plt.legend(loc='upper right')
plt.xlabel('Redshift')
plt.ylabel('volume fraction of hot gas(> 1e6)')
figname="volfrac.png"
print("writing :", figname)
plt.savefig(figname)
'''
'''
simdir="/u/sraghu/sim/SHUB/b256/smbhstar"
outnum=10
yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)

simdir="/u/sraghu/sim/SHUB/b256/smbhSN"
outnum=10
yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)

simdir="/u/sraghu/sim/SHUB/b256/agnstar"
outnum=10
yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)

simdir="/u/sraghu/sim/SHUB/b256/agnSN"
outnum=10
yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)
'''

'''
#compare hmf
simdir_1="/u/sraghu/Aniket_test"
simdir_2="/u/sraghu/sim/SHUB/b256/SN5"
outnum_arr = [7, 7]
simdir_arr = [simdir_1, simdir_2]#, simdir_3, simdir_4]
simtyp_arr = ["Aniket_test", "Shubham_test"]
fitfunc_arr = []

isim=0
for simdir in simdir_arr:
  outnum = outnum_arr[isim]  
  yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)
  isim = isim + 1
yt_funcs.compare_hmf(simdir_arr, simtyp_arr, outnum_arr, fitfunc_arr)
'''

'''
simdir_0="/u/sraghu/sim/SHUB/b256/turbstar"
simdir_1="/u/sraghu/sim/SHUB/b256/smbhstar"
simdir_2="/u/sraghu/sim/SHUB/b256/smbhSN"
simdir_3="/u/sraghu/sim/SHUB/b256/agnstar"
simdir_4="/u/sraghu/sim/SHUB/b256/agnSN"
simdir_arr = [simdir_0]
simtyp_arr = [ "SN" ]#,"star+sink", "star+SN+sink", "star+sink+AGN", "star+sink+SN+AGN"]
boxlen_comov        = 10
outnum_arr = [6, 10, 10, 10, 10] 
'''

simdir_0="/u/sraghu/sim/SHUB/b256/SN"
simdir_1="/u/sraghu/sim/SHUB/b256/SN_14"
simdir_2="/u/sraghu/sim/SHUB/b128/SN"
simdir_3="/u/sraghu/aniket_test"
simdir_4="/u/sraghu/sim/SHUB/b256/agnSN"

outnum_arr = [10, 10, 10, 10, 10]
simdir_arr = [simdir_0]# simdir_2, simdir_3, simdir_4]
simtyp_arr = ["8-16", "8-14", "7-16", "star+sink+AGN", "star+SN+sink+AGN"]

plotanal=False
plotdata=True
#compare sfr
iout=0
for simdir in simdir_arr:
  outnum = outnum_arr[iout]
  yt_funcs.write_starfile(simdir, outnum,0)
  iout = iout+1
yt_funcs.compare_sfr(simdir_arr, simtyp_arr ,outnum_arr, plotanal, plotdata )


'''
simdir_arr = [simdir_1, simdir_3, simdir_4]
simtyp_arr  = [ "star",  "sink_star", "sink_feed"]
log_M_min = 3
log_M_max = 13
delta_log_M = 0.1
yt_funcs.compare_star_mass_function(simdir_arr, simtyp_arr, outnum, log_M_min, log_M_max, delta_log_M)
'''

'''
#simdir_arr = [simdir_3, simdir_4]
#simtyp_arr  = [ "sink_star", "sink_feed"]
yt_funcs.create_halo_catalog(simdir_4, outnum, 0, 0)
yt_funcs.sink_vs_star_masstot_halo(simdir_4, "sinkfeed", outnum)
'''

#simdir="/u/sraghu/sim/SHUB/b128/smbhstar"
#simtyp="smbhstar"
#outnum=15
#yt_funcs.plot_proj_gasdens(simdir, outnum, simtyp)
#yt_funcs.plot_proj_gastemp(simdir, outnum, simtyp)
#yt_funcs.plot_proj_DMdens(simdir, outnum, simtyp)
#yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)
#yt_funcs.plot_proj_halo_gasdens(simdir, outnum, simtyp,1)

#yt_funcs.write_halos(simdir, outnum)
