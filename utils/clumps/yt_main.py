import yt_funcs

'''
#compare hmf 
simdir_1="/u/sraghu/sim/SHUB/b128/star"
simdir_2="/u/sraghu/sim/SHUB/b128/smbhstar"
outnum=13

simdir_arr = [simdir_1, simdir_2]
simtyp_arr  = [ "star", "star_sink"]
fitfunc_arr = [1,2,3]
for simdir in simdir_arr: 
  yt_funcs.create_halo_catalog(simdir, outnum, 0, 0)
yt_funcs.compare_hmf(simdir_arr, simtyp_arr, outnum, fitfunc_arr)
'''

'''
#compare sfr
simdir_1="/u/sraghu/sim/SHUB/b128/star"
simdir_2="/u/sraghu/sim/SHUB/b128/smbhstar"
outnum=16

simdir_arr = [simdir_1, simdir_2]
simtyp_arr  = [ "star", "star_sink"]
for simdir in simdir_arr:
  yt_funcs.write_starfile(simdir, outnum,1)
yt_funcs.compare_sfr(simdir_arr, simtyp_arr ,outnum )
'''


#simdir="/u/sraghu/sim/CRAL/b128/star"
#simname = "star"
#simdir_arr = [simdir]
#simname_arr = [simname]
#outnum=2

#yt_funcs.create_halo_catalog(simdir, outnum, 0)
#yt_funcs.plot_hmf(simdir, outnum, 1)




#simdir_arr  = [simdir_1, simdir_2]

#yt_funcs.write_starfile(simdir, outnum)
#star_masses = yt_funcs.read_star_prop(simdir, outnum, 5)
#print(star_masses)


#simdir_1="/u/sraghu/sim/SHUB/b128/star"
#simdir_2="/u/sraghu/sim/CRAL/b128/star"
#outnum=16
#yt_funcs.prop_diffsq(simdir_1, simdir_2, outnum)
