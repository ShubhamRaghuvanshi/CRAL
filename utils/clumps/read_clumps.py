import cfuncs
import math
import matplotlib.pyplot as plt

#simdir_1="/u/sraghu/sim/SHUB/b128/smbh"
#simdir_2="/u/sraghu/sim/SHUB/b128/smbhstar"
#sinkid_1 = cfuncs.give_massive_sinkid(simdir_1, 200)
#sinkid_2 = cfuncs.give_massive_sinkid(simdir_2, 200)
#simdir_arr = [simdir_1, simdir_2]
#symnam_arr = ["smbh", "smbhstar"]
#sinkid_arr = [1, 1]
#cfuncs.compare_sinkmasstot(simdir_arr, symnam_arr, sinkid_arr)  
#cfuncs.compare_sinkdmdt  (simdir_arr, symnam_arr, sinkid_arr)  

simdir = "/u/sraghu/sim/SHUB/b128/smbhstar"
label  = "smbhstar"
cfuncs.star_vs_sink_mass(simdir, label, 1)
#cfuncs.plot_sinksmasses(simdir, label, 20)
#sinkid = 7
#cfuncs.plot_sinkdmdt(simdir, label, sinkid)

'''
simdir="/u/sraghu/sim/SHUB/b128/smbh2"
Nsinks = 200
massive_id = cfuncs.give_massive_sinkid(simdir, Nsinks)
print(massive_id)
'''

'''
#give most massive sink id 
simdir="/u/sraghu/sim/SHUB/b128/smbh2"
Nsink=203
massive_id_1 = 1
msinkmax = 0
for isink in range (1, Nsink+1) :
  sinkmass   = cfuncs.sink_prop_return(simdir, isink, 1)
  Ntime = len(sinkmass)
  if(sinkmass[Ntime -1 ] > msinkmax ):
    msinkmax = sinkmass[Ntime -1 ]
    massive_id_1 = isink  

print("massive sink : ", massive_id_1)


simdir="/u/sraghu/sim/SHUB/b128/smbhstar"
Nsink=203
massive_id_2 = 1
msinkmax = 0
for isink in range (1, Nsink+1) :
  sinkmass   = cfuncs.sink_prop_return(simdir, isink, 1)
  Ntime = len(sinkmass)
  if(sinkmass[Ntime -1 ] > msinkmax ):
    msinkmax = sinkmass[Ntime -1 ]
    massive_id_2 = isink

print("massive sink : ", massive_id_2)



#plot mass evolution of a sink
simdir="/u/sraghu/sim/SHUB/b128/smbh2"
middlename="sinkandstar"
sinkid = massive_id_1
sinkmass = cfuncs.sink_prop_return(simdir, sinkid, 1)
aexp_arr    = cfuncs.sink_prop_return(simdir, sinkid, 10)

Ntime        = len(aexp_arr)
Z_arr        = [] 

for itime in range(0, Ntime):
  aexp = aexp_arr[itime]
  z    = 1.0/aexp -1.0
  cfuncs.give_units(aexp)
  sinkmass[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmass[itime]
  Z_arr.append(z)

plt.plot(Z_arr, sinkmass,  label='sink', marker='o', linestyle='-')

#plot mass evolution of a sink
simdir="/u/sraghu/sim/SHUB/b128/smbhstar"
middlename="sinkandstar"
sinkid = massive_id_2
sinkmass = cfuncs.sink_prop_return(simdir, sinkid, 1)
aexp_arr    = cfuncs.sink_prop_return(simdir, sinkid, 10)

Ntime        = len(aexp_arr)
Z_arr        = []

for itime in range(0, Ntime):
  aexp = aexp_arr[itime]
  z    = 1.0/aexp -1.0
  cfuncs.give_units(aexp)
  sinkmass[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmass[itime]
  Z_arr.append(z)

plt.plot(Z_arr, sinkmass,  label='sink_and_star', marker='o', linestyle='-')


plt.xlabel('Redshift')
#plt.xscale('log')
plt.yscale('log')
plt.ylabel('Msink[Msun]')
plt.gca().invert_xaxis()
plt.title('')
plt.legend()
imgname = "msink_z_" + middlename  + ".png"
plt.tight_layout()
plt.savefig(imgname)
'''


'''
#plot accretion rate of a sink

simdir="/u/sraghu/sim/SHUB/b128/smbh_3"
middlename="sinkandstar"
sinkid = 3
sink_dmBHdt = cfuncs.sink_prop_return(simdir, sinkid, 9)
aexp_arr    = cfuncs.sink_prop_return(simdir, sinkid, 10)

Ntime        = len(aexp_arr)
Z_arr        = [] 

aexp  = 0.166761995903719
cfuncs.give_units(aexp)
print("scale T :", cfuncs.scale_T)

for itime in range(0, Ntime):
  aexp = aexp_arr[itime]
  z    = 1.0/aexp -1.0
  cfuncs.give_units(aexp)
  sink_dmBHdt[itime]   = (cfuncs.scale_M/cfuncs.Msun) *( cfuncs.Myr/cfuncs.scale_T) * sink_dmBHdt[itime]
  #sinkmass[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmass[itime]
  Z_arr.append(z)


plt.clf()
plt.plot(Z_arr, sink_dmBHdt,  label='', marker='o', linestyle='-')
plt.xlabel('Redshift')
#plt.xscale('log')
plt.yscale('log')
plt.ylabel('dmdsink_dt[Msun/Myr]')
plt.gca().invert_xaxis()
plt.title('')
imgname = "dmdt_z_" + middlename  + ".png"
plt.savefig(imgname)
'''


'''
#plot masses of Nsink number of sinks
simdir="/u/sraghu/sim/SHUB/b128/smbhstar"
Nsink=10
for isink in range (1, Nsink+1) :
  #sink_posx    = cfuncs.sink_prop_return(simdir, isink, 2)
  sinkmasses   = cfuncs.sink_prop_return(simdir, isink, 1)
  #aexp_arr     = cfuncs.sink_prop_return(simdir, isink, 22)
  aexp_arr     = cfuncs.sink_prop_return(simdir, isink, 10)
  Ntime        = len(aexp_arr)
  Z_arr        = [] 

  for itime in range(0, Ntime):
    aexp = aexp_arr[itime]
    z    = 1.0/aexp -1.0
    cfuncs.give_units(aexp)
    sinkmasses[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmasses[itime]
    #sink_posx[itime]   = (cfuncs.scale_L/cfuncs.Kpc) * sink_posx[itime]
    Z_arr.append(z)

  plt.plot(Z_arr, sinkmasses,  label='',  linestyle='-')
plt.gca().invert_xaxis()  
plt.xlabel('Redshift')
#plt.xscale('log')
plt.yscale('log')
plt.ylabel('Msink[Msun]')
#plt.ylabel('Xpos')
plt.title('')
plt.savefig("sinkmassall_smbhstar.png")
'''

'''
#compare total sinkmasses
simdir_1="/u/sraghu/sim/SHUB/b128/smbh"
simdir_2="/u/sraghu/sim/SHUB/b128/smbhstar"
outnum=1

simdir_arr = [simdir_1,simdir_2]
simtyp_arr  = [ "sink", "star_sink"]
sinkid       = 1 

isim =0 
for simdir in simdir_arr:
  print("simdir: ", simdir)
  aexp_arr      = cfuncs.sink_prop_return(simdir, sinkid, 10)
  sinkmasstot   = cfuncs.sink_prop_return(simdir, sinkid, 11)

  Ntime        = len(aexp_arr)
  Z_arr        = [] 

  for itime in range(0, Ntime):
    aexp = aexp_arr[itime]
    z    = 1.0/aexp -1.0
    cfuncs.give_units(aexp)
    sinkmasstot[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmasstot[itime]
    Z_arr.append(z)

  plt.plot(Z_arr, sinkmasstot,  label=simtyp_arr[isim],  linestyle='-')
  isim = isim + 1
plt.gca().invert_xaxis()  
plt.xlabel('Redshift')
#plt.xscale('log')
plt.yscale('log')
plt.ylabel('MsinkTot[Msun]')
#plt.ylabel('Xpos')
plt.legend()
plt.title('')
plt.savefig("sinkmasstot_1.png")
'''

'''
#plot total star mass vs total sink mass w.r.t redshift 
simdir="/u/sraghu/sim/SHUB/b128/smbhstar"
sinkid       = 1 
sinknum_char = str(sinkid).zfill(5)

aexp_arr      = cfuncs.sink_prop_return(simdir, sinkid, 10)
sinkmasstot   = cfuncs.sink_prop_return(simdir, sinkid, 11)
starmasstot   = cfuncs.sink_prop_return(simdir, sinkid, 12)
Ntime        = len(aexp_arr)
Z_arr        = [] 

for itime in range(0, Ntime):
  aexp = aexp_arr[itime]
  z    = 1.0/aexp -1.0
  cfuncs.give_units(aexp)
  sinkmasstot[itime]   = (cfuncs.scale_M/cfuncs.Msun) * sinkmasstot[itime]
  starmasstot[itime]   = (cfuncs.scale_M/cfuncs.Msun) * starmasstot[itime]
  Z_arr.append(z)


plt.plot(Z_arr, sinkmasstot,  label='M_sinktot',  linestyle='-')
plt.plot(Z_arr, starmasstot,  label='M_startot',  linestyle='-')
plt.gca().invert_xaxis()  
plt.xlabel('Redshift')
#plt.xscale('log')
plt.yscale('log')
plt.ylabel('Mass[Msun]')
#plt.ylabel('Xpos')
plt.legend()
plt.title('')
plt.savefig("sinkstar_masstot_128_croblisk.png")
'''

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
