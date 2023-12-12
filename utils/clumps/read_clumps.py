import cfuncs
import math
import matplotlib.pyplot as plt

#simdir="/u/sraghu/sim/CRAL/b128/smbh"
simdir="/u/sraghu/sim/SHUB/b128/smbh"

sinkid       = 3 
sinknum_char = str(sinkid).zfill(5)
middlename = "128"

'''
sinkmasses   = cfuncs.sink_prop_return(simdir, sinkid, 1)

#sink_dmBHdt  = cfuncs.sink_prop_return(simdir, sinkid, 12)
sink_dmBHdt  = cfuncs.sink_prop_return(simdir, sinkid, 9)

#aexp_arr     = cfuncs.sink_prop_return(simdir, sinkid, 22)
aexp_arr     = cfuncs.sink_prop_return(simdir, sinkid, 10)

#sinkages     = cfuncs.sink_prop_return(simdir, sinkid, 11)
sinkages     = cfuncs.sink_prop_return(simdir, sinkid, 8)

#sink_posx    = cfuncs.sink_prop_return(simdir, sinkid, 2)
#sink_posy    = cfuncs.sink_prop_return(simdir, sinkid, 3)
#sink_posz    = cfuncs.sink_prop_return(simdir, sinkid, 4)


Z_arr        = []
Ntime        = len(sinkmasses)

for itime in range(0, Ntime):
  aexp = aexp_arr[itime]
  z    = 1.0/aexp -1.0
  cfuncs.give_units(aexp)
  sinkmasses[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmasses[itime]
  sinkages[itime]     = (cfuncs.scale_T/cfuncs.Myr)  * sinkages[itime]/1000.0
  sink_dmBHdt[itime]  = (cfuncs.scale_M/cfuncs.scale_T)*(cfuncs.Myr/cfuncs.Msun)  * sink_dmBHdt[itime]
  #sink_posx[itime]   = (cfuncs.scale_L/cfuncs.Kpc) * sink_posx[itime]
  #sink_posy[itime]   = (cfuncs.scale_L/cfuncs.Kpc) * sink_posy[itime]
  Z_arr.append(z)
  #print(itime+1, sinkmasses[itime], sinkages[itime], 1.0/aexp -1.0)

#dr_arr = []
#for itime in range(0, Ntime):
#  dx = sink_posx[itime] - sink_posx[0] 
#  dy = sink_posy[itime] - sink_posy[0] 
#  dz = sink_posz[itime] - sink_posz[0] 
#  dr = math.sqrt(dx*dx + dy*dy + dz*dz)
#  dr_arr.append(dr)

plt.plot(sinkages, sinkmasses,  label='', marker='o', linestyle='-')
plt.xlabel('sinkage[Gyr]')
plt.xscale('log')
plt.yscale('log')
plt.ylabel('sinkmass[Msun]')
plt.title('')
imgname = simdir + "/smass_age_" + middlename + "_" + sinknum_char + ".png"
plt.savefig(imgname)

plt.clf()
plt.yscale('log')
plt.plot(Z_arr, sinkmasses,  label='', marker='o', linestyle='-')
plt.xlabel('Redshift')
plt.ylabel('sinkmass[Msun]')
plt.title('')
imgname = simdir + "/smass_z_" + middlename + "_" + sinknum_char + ".png"
plt.savefig(imgname)


plt.clf()
plt.plot(sinkages, sink_dmBHdt,  label='', marker='o', linestyle='-')
plt.xlabel('sinkage[Gyr]')
plt.xscale('log')
plt.yscale('log')
plt.ylabel('dmdsink_dt[Msun/Myr]')
plt.title('')
imgname = simdir + "/dmdt_age_" + middlename + "_" + sinknum_char + ".png"
plt.savefig(imgname)

#plt.clf()
#plt.plot(sinkages, dr_arr,  label='', marker='o', linestyle='-')
#plt.xlabel('sinkage[Gyr]')
#plt.xscale('log')
#plt.yscale('log')
#plt.ylabel('dr[Kpc]')
#plt.title('')
#plt.savefig("dr_age_128.png")
'''


Nsink=124
for isink in range (1, Nsink+1) :
  sink_posx    = cfuncs.sink_prop_return(simdir, isink, 2)
  #sinkmasses   = cfuncs.sink_prop_return(simdir, isink, 1)
  aexp_arr     = cfuncs.sink_prop_return(simdir, isink, 10)
  Ntime        = len(aexp_arr)
  Z_arr        = [] 

  for itime in range(0, Ntime):
    aexp = aexp_arr[itime]
    z    = 1.0/aexp -1.0
    cfuncs.give_units(aexp)
    #sinkmasses[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmasses[itime]
    sink_posx[itime]   = (cfuncs.scale_L/cfuncs.Kpc) * sink_posx[itime]
    Z_arr.append(z)

  plt.plot(Z_arr, sink_posx,  label='',  linestyle='-')
plt.gca().invert_xaxis()  
plt.xlabel('Redshift')
#plt.xscale('log')
plt.yscale('log')
#plt.ylabel('Msink[Msun]')
plt.ylabel('Xpos')
plt.title('')
plt.savefig("sinkpos_128.png")


'''
NTask = 64
outnum=15
cfuncs.read_units(simdir, outnum)
print("")
print("------------------------------------------------")
print("Z :",         cfuncs.Z )
print("scale_L : ",  cfuncs.scale_L)
print("scale_d : ",  cfuncs.scale_d)
print("scale_T : ",  cfuncs.scale_T)
print("scale_nH : ", cfuncs.scale_nH)
print("scale_M : ", cfuncs.scale_M)
print("scale_M : ", "{:e}".format(cfuncs.scale_M*cfuncs.h/cfuncs.Msun), "Msun/h")
print("------------------------------------------------")
print("")

cfuncs.merge_clump_props(simdir, outnum, NTask )
cfuncs.merge_halo_props(simdir, outnum, NTask )

clump_masses = cfuncs.read_clump_prop(simdir, outnum, 10)
clump_denses = cfuncs.read_clump_prop(simdir, outnum, 9)
clump_indexs = cfuncs.read_clump_prop(simdir, outnum, 0)
clump_host   = cfuncs.read_clump_prop(simdir, outnum, 12)
halos_indexs = cfuncs.read_halo_prop(simdir, outnum, 0)
halos_indexs = cfuncs.read_halo_prop(simdir, outnum, 6)
sink_masses  = cfuncs.read_sink_prop(simdir, outnum, 1)

print("")
print("------------------------------------------------")
print("Number of clumps read : ", len(clump_masses))
print("Number of halos read : ", len(halos_indexs))
print("------------------------------------------------")
print("")


clump_masses = [cmass * cfuncs.scale_M/cfuncs.Msun for cmass in clump_masses]
Nclump = len(clump_masses)
Nhalo  = len(halos_indexs)
Nsink  = len(sink_masses)

Ncand =0 
Nhost=0
for iclump in range(0, Nclump) :
  for ihalo in range(0, Nhalo):
    if(  halos_indexs[ihalo] == clump_indexs[iclump]  ) :
      if( clump_masses[iclump] > cfuncs.mass_halo_AGN  and clump_masses[iclump] > cfuncs.mass_clump_AGN  and clump_denses[iclump] > cfuncs.n_star/cfuncs.scale_nH) :
        Ncand = Ncand + 1
      if(clump_host[iclump]==1) :
        Nhost = Nhost + 1
      break

print("Z :",         cfuncs.Z )
print("Number of candicate clump for sink : ",Ncand)        
print("Number of sinks : ",Nsink)
print("Number of hosts : ",Nhost)
print("------------------------------------------------")
print("")
'''