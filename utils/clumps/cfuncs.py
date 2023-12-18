import os 
import matplotlib.pyplot as plt

#constants 
pi = 3.14159265
Kilo = 1e3
million = 1e6
Mpc = 3.0856e24 #cm
pc = 3.0856e18
Kpc = 3.0856e21
Msun = 1.988e33 #g
yr = 31536000.0 #sec
Myr = yr*million
G_cgs = 6.674e-8
mH = 1.6735575e-24
mP = 1.6726219e-24
X = 0.76
h = 0.703100835997471
Om = 0.276
G_cgs = 6.674e-8
H0 = 70.3/h # h(km/s)/Mpc

#cgs  units
unit_M            = Msun
unit_L            = Mpc
unit_T            = 1.0
unit_vel          = unit_L/unit_T
unit_E            = unit_M*unit_vel*unit_vel
unit_rho          = unit_M/(unit_L*unit_L*unit_L)

#
G                 = G_cgs*unit_M*unit_T*unit_T/( unit_L*unit_L*unit_L )
H0_sys            = (H0*Kilo/Mpc)*unit_T*100.0
rho_crit0         = (3.0*H0_sys*H0_sys)/(8.0*pi*G)

#params
boxlength         = 10.0 #h^-1 Mpc
mass_halo_AGN     = 1e9  
mass_clump_AGN    = 1e9  
n_star            = 0.1

#code units 
Z         = 1.0
scale_M   = 1.0
scale_L   = 1.0
scale_T   = 1.0
scale_d   = 1.0
scale_nH  = 1.0
scale_vel = 1.0
def give_units(aexp):
  global Z
  global scale_M
  global scale_L
  global scale_T
  global scale_d
  global scale_nH
  global scale_vel

  Lx          = boxlength # h^-1 mpc
  Ly          = Lx
  Lz          = Lx
  V           = Lx*Ly*Lz
  M_V         = rho_crit0*Om*V

  scale_L     = (aexp*boxlength/h)*unit_L
  scale_M     = (M_V/h)*unit_M
  scale_d     = (rho_crit0*Om*h*h/( aexp*aexp*aexp )) *unit_rho
  scale_T     = aexp*aexp/( h * 1e5) *unit_L
  scale_nH    = X*scale_d/mH
  scale_vel   = (scale_L/scale_T)*unit_vel

def read_units(simdir, outnum):
  global Z
  global scale_M
  global scale_L
  global scale_T
  global scale_d
  global scale_nH
  global scale_vel

  outnumn_char = str(outnum).zfill(5)
  outdir = simdir+'/output_' + outnumn_char
 
  aexp    = None
  scale_L = None 
  scale_d = None
  scale_T = None 
  with open(outdir+'/info_'+outnumn_char+'.txt' , 'r') as file:
    for line in file:
      if 'aexp' in line:
        aexp = float(line.split()[2])
      if 'unit_l' in line:
        scale_L = float(line.split()[2])
      if 'unit_d' in line:
        scale_d = float(line.split()[2])
      if 'unit_t' in line:
        scale_T = float(line.split()[2])
        break
  if(aexp == None or scale_L == None or scale_d == None or scale_T == None ) :
    raise ValueError(' units not read ')
  Z           = 1.0/aexp - 1.0
  scale_nH    = X/mH * scale_d
  scale_M     = scale_d*scale_L*scale_L*scale_L
  scale_vel   = (scale_L/scale_T)*unit_vel
  
 
def merge_clump_props(simdir, outnum, NTask ) :
  outnumn_char = str(outnum).zfill(5)
  outdir=simdir+"/output_"+outnumn_char
  merged_file=outdir+"/clump_"+outnumn_char+".txt" 

  if( not os.path.exists(merged_file) ) :
    with open(merged_file, 'w') as output:  
      for thistask in range(1, NTask+1):
        thistask_char = str(thistask).zfill(5)
        filename = outdir + "/clump_"+ outnumn_char +  ".txt"  + thistask_char
        linenum=0
        with open(filename , 'r') as datafile:
          for line in datafile:
            if(thistask==1 and linenum ==0):
              output.write(line )  
            linenum = linenum+1
            if(linenum > 1):
              output.write(line )
  else :
    print("merged clump file already exists")

def merge_halo_props(simdir, outnum, NTask ) :
  outnumn_char = str(outnum).zfill(5)
  outdir=simdir+"/output_"+outnumn_char
  merged_file=outdir+"/halo_"+outnumn_char+".txt" 

  if( not os.path.exists(merged_file) ) :
    with open(merged_file, 'w') as output:  
      for thistask in range(1, NTask+1):
        thistask_char = str(thistask).zfill(5)
        filename = outdir + "/halo_"+ outnumn_char +  ".txt"  + thistask_char
        linenum=0
        with open(filename , 'r') as datafile:
          for line in datafile:
            if(thistask==1 and linenum ==0):
              output.write(line )  
            linenum = linenum+1
            if(linenum > 1):
              output.write(line )
  else :
    print("merged halo file already exists")


def read_clump_prop(simdir, outnum, propnum):
  outnum_char = str(outnum).zfill(5)
  outdir = simdir+'/output_' + outnum_char
  outfile = outdir+ "/clump_"+ outnum_char + ".txt"
  cmass_arr = []
  with open(outfile, 'r') as clumpfile:
    numline=0
    for line in clumpfile:
      numline = numline + 1
      if(numline > 1):
        cmass = float(line.split()[propnum])      
        cmass_arr.append(cmass) 
  return cmass_arr

def read_halo_prop(simdir, outnum, propnum):
  outnum_char = str(outnum).zfill(5)
  outdir = simdir+'/output_' + outnum_char
  outfile = outdir+ "/halo_"+ outnum_char + ".txt"
  hmass_arr = []
  with open(outfile, 'r') as clumpfile:
    numline=0
    for line in clumpfile:
      numline = numline + 1
      if(numline > 1):
        hmass = float(line.split()[propnum])      
        hmass_arr.append(hmass) 
  return hmass_arr

def read_sink_prop(simdir, outnum, propnum):
  outnum_char = str(outnum).zfill(5)
  outdir = simdir+'/output_' + outnum_char
  outfile = outdir+ "/sink_"+ outnum_char + ".csv"
  hmass_arr = []
  with open(outfile, 'r') as clumpfile:
    numline=0
    for line in clumpfile:
      numline = numline + 1
      if(numline > 2):
        hmass = float(line.split(',')[propnum])      
        hmass_arr.append(hmass) 
  return hmass_arr

def sink_prop_return(simdir, sinknum, propnum):
  outdir=simdir+"/sinkdata" 
  sinknum_char = str(sinknum).zfill(5)
  outfile=outdir+"/sink_"+sinknum_char+".csv"
  #print(outfile) 
  prop_arr = []
  with open(outfile, 'r') as sinkfile:
    for line in sinkfile:
      propval = float(line.split(',')[propnum])      
      prop_arr.append(propval) 
  return prop_arr


def give_massive_sinkid(simdir, Nsink):
  massive_id = 1
  msinkmax = 0
  for isink in range (1, Nsink+1) :
    sinkmass   = sink_prop_return(simdir, isink, 1)
    Ntime      = len(sinkmass)
    if(sinkmass[Ntime -1 ] > msinkmax ):
      msinkmax = sinkmass[Ntime -1 ]
      massive_id = isink  

  print("massive sink : ", massive_id)
  return massive_id

cbar = ['r', 'g', 'b', 'k']
mbar = ["o", "^", "s", "h", "D" ]

def compare_sinkmasses(simdir_arr, label_arr, sinkid_arr) :
  plt.xlabel('Redshift')
  plt.ylabel('Msink[Msun]')
  plt.title('Sinkmasses')
  plt.yscale('log')

  isink =0
  imgname = "sinkmass" 
  for simdir in simdir_arr :
    sinkid   = sinkid_arr[isink]
    plabel   = label_arr[isink]
    sinkmass = sink_prop_return(simdir, sinkid, 1)
    aexp_arr = sink_prop_return(simdir, sinkid, 10)

    Ntime        = len(aexp_arr)
    Z_arr        = []

    for itime in range(0, Ntime):
      aexp = aexp_arr[itime]
      z    = 1.0/aexp -1.0
      give_units(aexp)
      sinkmass[itime]   = (scale_M/Msun) * sinkmass[itime]
      Z_arr.append(z)
    plt.plot(Z_arr, sinkmass,  label=plabel, color=cbar[isink] ,marker='o', linestyle='-')
    imgname = imgname + "_" + plabel
    isink   = isink + 1
  plt.legend()
  plt.gca().invert_xaxis()
  plt.tight_layout()
  imgname = imgname + ".png"
  plt.savefig(imgname)

def compare_sinkdmdt(simdir_arr, label_arr, sinkid_arr) :
  plt.xlabel('Redshift')
  plt.ylabel('dmdsink_dt[Msun/Myr]')
  plt.title('Sink accretion rate')
  plt.yscale('log')

  isink =0
  imgname = "dmdt_z" 
  for simdir in simdir_arr :
    sinkid      = sinkid_arr[isink]
    plabel      = label_arr[isink]
    sink_dmBHdt = sink_prop_return(simdir, sinkid, 9)
    aexp_arr    = sink_prop_return(simdir, sinkid, 10)

    Ntime        = len(aexp_arr)
    Z_arr        = []

    for itime in range(0, Ntime):
      aexp = aexp_arr[itime]
      z    = 1.0/aexp -1.0
      give_units(aexp)
      sink_dmBHdt[itime]  = (scale_M/Msun)*(Myr/scale_T)*sink_dmBHdt[itime]
      Z_arr.append(z)
    plt.plot(Z_arr, sink_dmBHdt,  label=plabel, color=cbar[isink] ,marker='o', linestyle='-')
    imgname = imgname + "_" + plabel
    isink   = isink + 1
  plt.legend()
  plt.gca().invert_xaxis()
  plt.tight_layout()
  imgname = imgname + ".png"
  plt.savefig(imgname)

def plot_sinksmasses(simdir, labl, Nsinks) :

  for isink in range(1, Nsinks + 1):
    sinkmass    = sink_prop_return(simdir, isink, 1)
    aexp_arr    = sink_prop_return(simdir, isink, 10)
  
    Ntime       = len(aexp_arr)
    Z_arr       = [] 

    for itime in range(0, Ntime):
      aexp = aexp_arr[itime]
      z  = 1.0/aexp -1.0
      give_units(aexp)
      sinkmass[itime]   = (scale_M/Msun) * sinkmass[itime]
      Z_arr.append(z)

    plt.plot(Z_arr, sinkmass)
  plt.xlabel('Redshift')
  plt.ylabel('Msink[Msun')
  plt.title('')
  plt.yscale('log')
  plt.gca().invert_xaxis()
  plt.tight_layout()
  imgname = "sinksmasses_z_" + labl  + ".png"
  plt.savefig(imgname)


def plot_sinkdmdt(simdir, labl, sinkid) :

  sink_dmBHdt = sink_prop_return(simdir, sinkid, 9)
  aexp_arr    = sink_prop_return(simdir, sinkid, 10)
  
  Ntime       = len(aexp_arr)
  Z_arr       = [] 

  for itime in range(0, Ntime):
    aexp = aexp_arr[itime]
    z  = 1.0/aexp -1.0
    give_units(aexp)
    sink_dmBHdt[itime]  = (scale_M/Msun)*(Myr/scale_T)*sink_dmBHdt[itime]
    Z_arr.append(z)

  plt.plot(Z_arr, sink_dmBHdt, label=labl, color=cbar[0] ,marker='o', linestyle='-')
  plt.xlabel('Redshift')
  plt.ylabel('dmdsink_dt[Msun/Myr]')
  plt.title('')
  plt.yscale('log')
  plt.legend()
  plt.gca().invert_xaxis()
  plt.tight_layout()
  imgname = "dmdt_z_" + labl  + ".png"
  plt.savefig(imgname)


def compare_sinkmasstot(simdir_arr, label_arr, sinkid_arr) :
  plt.xlabel('Redshift')
  plt.ylabel('Msink[Msun]')
  plt.title('Sinkmasses')
  plt.yscale('log')

  isink =0
  imgname = "sinkmasstot" 
  for simdir in simdir_arr :
    sinkid   = sinkid_arr[isink]
    plabel   = label_arr[isink]
    sinkmasstot = sink_prop_return(simdir, sinkid, 11)
    aexp_arr    = sink_prop_return(simdir, sinkid, 10)

    Ntime        = len(aexp_arr)
    Z_arr        = []

    for itime in range(0, Ntime):
      aexp = aexp_arr[itime]
      z    = 1.0/aexp -1.0
      give_units(aexp)
      sinkmasstot[itime]   = (scale_M/Msun) * sinkmasstot[itime]
      Z_arr.append(z)
    plt.plot(Z_arr, sinkmasstot,  label=plabel, color=cbar[isink] ,marker='o', linestyle='-')
    imgname = imgname + "_" + plabel
    isink   = isink + 1
  plt.legend()
  plt.gca().invert_xaxis()
  plt.tight_layout()
  imgname = imgname + ".png"
  plt.savefig(imgname)

#plot total star mass vs total sink mass w.r.t redshift
def star_vs_sink_masstot(simdir, labl, sinkid):
  aexp_arr     = sink_prop_return(simdir, sinkid, 10)
  sinkmasstot  = sink_prop_return(simdir, sinkid, 11)
  starmasstot  = sink_prop_return(simdir, sinkid, 12)
  Ntime        = len(aexp_arr)
  Z_arr        = [] 

  for itime in range(0, Ntime):
    aexp = aexp_arr[itime]
    z    = 1.0/aexp -1.0
    give_units(aexp)
    sinkmasstot[itime]   = (scale_M/Msun) * sinkmasstot[itime]
    starmasstot[itime]   = (scale_M/Msun) * starmasstot[itime]
    Z_arr.append(z)


  plt.plot(Z_arr, sinkmasstot,  label='M_sinktot', color=cbar[0], linestyle='-')
  plt.plot(Z_arr, starmasstot,  label='M_startot', color=cbar[1], linestyle='-')
  plt.gca().invert_xaxis()  
  plt.xlabel('Redshift')
  plt.yscale('log')
  plt.ylabel('Mass[Msun]')
  plt.legend()
  plt.title('')
  imgname = "sinkvsstar_masstot_"+ labl +".png"
  plt.savefig(imgname)



