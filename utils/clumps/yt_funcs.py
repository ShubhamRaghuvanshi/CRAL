import yt 
from yt.extensions.astro_analysis.halo_analysis import HaloCatalog
import os
import numpy as np
import matplotlib.pyplot as plt
from halo_mass_function import *
from sfr_spectrum import * 

# HOP(HaloFinderOverDensity)
finder_kwargs_hop = {
    "threshold":80,  
    "ptype":"DM"
}

# FOF
finder_kwargs_fof = {
    "padding": 0.02,       
    "link": 0.2, 
    "ptype": "DM"
}

# ROCKSTAR
finder_kwargs_rockstar = {
    "num_particles_min": 100,  
    "halo_finder_path": "/path/to/rockstar_executable"
}

FinderMethods = ['hop', 'fof', 'rockstar' ]
FinderKwargs  = [finder_kwargs_hop, finder_kwargs_fof, finder_kwargs_rockstar ] 

def create_halo_catalog(simdir, outnum, MethId, overwrite) :
  outnum_char=str(outnum).zfill(5)
  outdir = simdir+'/output_' + outnum_char
  halocatalog_file = outdir + '/info_'+ outnum_char + '/info_' + outnum_char +'.0.h5'

  if(overwrite) :
    print("overwriting :", halocatalog_file )


  if( not os.path.exists(halocatalog_file) ) :
    ds = yt.load(outdir)
    halo_catalog = HaloCatalog(data_ds=ds, finder_method=FinderMethods[MethId], finder_kwargs=FinderKwargs[MethId], output_dir = outdir)
    halo_catalog.create()
  else :
    print("Halo Catalog file already exists")

log_M_min = 9
log_M_max = 13
delta_log_M = 0.1
label_arr = ["PS", "JN", "ST", "WR", "TK" ]
cbar = ['r', 'g', 'b', 'k']
mbar = ["o", "^", "s", "h", "D" ]

# simply plot one hmf
def plot_hmf(simdir, outnum, fit_func): 

  outnum_char      = str(outnum).zfill(5)
  outdir           = simdir+'/output_' + outnum_char
  halocatalog_file = outdir + '/info_'+ outnum_char + '/info_' + outnum_char +'.0.h5'

  ds               = yt.load(halocatalog_file)
  Z                = ds.current_redshift
  ad               = ds.all_data()
    
  NumPart          = np.array( ad['halos', 'particle_number'] )  
  HMass            = np.array( ad["halos", "particle_mass"])
  halo_masses      = []
  
  for ihalo in range (0,len(NumPart)):
    if( NumPart[ihalo] > 60  ):
      halo_masses.append(HMass[ihalo])   

  Bins        = 10**np.arange(log_M_min, log_M_max + delta_log_M, delta_log_M)
  hist, edges = np.histogram(halo_masses, bins=Bins)
  bin_centers = (edges[1:] + edges[:-1]) / 2
  bin_widths  = edges[1:] - edges[:-1]
  dn_dlogm    = hist
  err         = np.sqrt(hist)

  hmf    = HaloMassFcn(halos_ds=ds, log_mass_min=math.log10(np.min(halo_masses)), log_mass_max=math.log10(np.max(halo_masses)), 
                       fitting_function=fit_func, num_sigma_bins= len(bin_widths) +1)
  n_anal = hmf.dndM_dM_analytic[:-1]/0.703
  n_anal = n_anal*1000.0*np.log10(bin_widths)
  m_anal = hmf.masses_analytic[:-1]

  anal_label = label_arr[fit_func -1]
  if(fit_func == 1):
      plt.title("DM HMF compared with Press-Schechter[PS]")
      funcname = 'ps'
  elif (fit_func == 2):
      plt.title("DM HMF compared with Jenkins[JN]")
      funcname = 'jn'
  elif (fit_func == 3):
      plt.title("DM HMF compared with Sheth-Tormen[ST]")
      funcname = 'st'        
  elif (fit_func == 4):
      plt.title("DM HMF compared with Warren[WR]")
      funcname = 'wr'
  elif (fit_func == 5):
      plt.title("DM HMF compared with Tinker[TK]")
      funcname = 'tk'
  else:
      ValueError("Invalid value for fitting function")
  

  plt.xscale('log')
  plt.yscale('log')
  plt.errorbar(bin_centers, dn_dlogm, yerr=err, fmt="o", capsize=3, label=f'[sim]Z={Z:.2f}')
  plt.plot(m_anal, n_anal, color='red',label=anal_label)
  plt.legend(loc='upper right')
  plt.savefig("hmf.png")
  
# compare hmf from with same outnum at same redshift
def compare_hmf(simdir_arr, simname_arr ,outnum ,fitfunc_arr): 

  outnum_char      = str(outnum).zfill(5)

  plt.xscale('log')
  plt.yscale('log')
  plt.xlabel("Halo Mass (Msun)")
  plt.ylabel("Number of Halos")
  

  iout=0
  for simdir in simdir_arr :

    outdir           = simdir+'/output_' + outnum_char
    halocatalog_file = outdir + '/info_'+ outnum_char + '/info_' + outnum_char +'.0.h5'

    ds               = yt.load(halocatalog_file)
    Z                = ds.current_redshift
    ad               = ds.all_data()  
    NumPart          = np.array( ad['halos', 'particle_number'] )  
    HMass            = np.array( ad["halos", "particle_mass"])
    halo_masses      = []

    if (iout == 0 ):
      title = "DM HMF" + f' [Z={Z:.2f}]'
      plt.title(title)

    for ihalo in range (0,len(NumPart)):
      if( NumPart[ihalo] > 60  ):
        halo_masses.append(HMass[ihalo])   

    Bins        = 10**np.arange(log_M_min, log_M_max + delta_log_M, delta_log_M)
    hist, edges = np.histogram(halo_masses, bins=Bins)
    bin_centers = (edges[1:] + edges[:-1]) / 2
    bin_widths  = edges[1:] - edges[:-1]
    dn_dlogm    = hist
    err         = np.sqrt(hist)  
    labl        = simname_arr[iout]
    plt.errorbar(bin_centers, dn_dlogm, yerr=err, fmt=mbar[iout], color=cbar[iout],capsize=3, label=labl)
    iout = iout + 1

  # now plot the analytical hmf
  ifunc=0
  for fit_func in fitfunc_arr : 
    hmf    = HaloMassFcn(halos_ds=ds, log_mass_min=math.log10(np.min(halo_masses)), log_mass_max=math.log10(np.max(halo_masses)), 
                       fitting_function=fit_func, num_sigma_bins= len(bin_widths) +1)
    n_anal = hmf.dndM_dM_analytic[:-1]/0.703
    n_anal = n_anal*1000.0*np.log10(bin_widths)
    m_anal = hmf.masses_analytic[:-1]
    anal_label = label_arr[fit_func -1]
    plt.plot(m_anal, n_anal, color=cbar[ifunc],label=anal_label)
    plt.legend(loc='upper right')
    ifunc = ifunc + 1
  plt.savefig("comp_hmf_2.png")


#star functions 
def write_starfile(simdir, outnum, overwrite):
  outnum_char      = str(outnum).zfill(5)
  outdir           = simdir+'/output_' + outnum_char
  sfr_file         = outdir + "/SFR_" +  outnum_char + ".out" 
  print("outdir : ", outdir)

  if(overwrite) :
    command = f'rm {sfr_file}'
    print("eceuting", command)
    os.system(command)   

  if( not os.path.exists(sfr_file) ) :     
    ds         = yt.load(outdir)
    ad         = ds.all_data()
    mass       = ad[("star", "particle_mass")].in_units('Msun')
    age        = ad[("star", "age")].in_units('Myr')
    ct         = ad[("star", "particle_birth_time")]

    threshold  = ds.quan(0.1, "Myr")
    mass_old   = mass[age > threshold]
    ct_old     = ct[age > threshold]
    sp         = ds.sphere("c", (10000.0, "kpc"))

    sfr  = StarFormationRate(ds, star_mass=mass_old, star_creation_time=ct_old, volume=sp.volume())
    #sfr = StarFormationRate(ds, star_mass=mass_old)
    #sfr = StarFormationRate(ds, data_source=ad, star_creation_time=ct_old)
    print("Writing : ", sfr_file)
    #print( "Number of stars particles :", len(star_mass))
    sfr.write_out(name=sfr_file)
  else :
    print(sfr_file, "already exists")  

def read_star_prop(simdir, outnum, propnum):
  outnum_char = str(outnum).zfill(5)
  outdir = simdir+'/output_' + outnum_char
  outfile = outdir+ "/SFR_"+ outnum_char + ".out"
  cmass_arr = []
  with open(outfile, 'r') as clumpfile:
    numline=0
    for line in clumpfile:
      numline = numline + 1
      if(numline > 1):
        cmass = float(line.split()[propnum])      
        cmass_arr.append(cmass) 
  return cmass_arr

# compare hmf from with same outnum at same redshift
def compare_sfr(simdir_arr, simname_arr ,outnum ): 

  outnum_char      = str(outnum).zfill(5)

  #plt.xscale('log')
  plt.yscale('log')
  plt.xlabel("Redshift(Z)")
  plt.ylabel(r"SFR $M_\odot$/yr/Mpcc ")
  
  mass_thres = 0.0 
  tage_thres = 0.0
  iout=0
  middlename=''
  for simdir in simdir_arr :
    outdir      = simdir+'/output_' + outnum_char
    sfr_file    = outdir + '/SFR_'+ outnum_char +'.out'
    Redshift    = []
    SFR         = []
    
    with open(sfr_file, 'r') as file:
      numline     = 0
      for line in file:
        numline = numline + 1
        if(numline > 1):
          tage = float(line.split()[0]) 
          mass = float(line.split()[5]) 
          if(mass > mass_thres and tage > tage_thres):
            sfrcc = float(line.split()[4])
            z     = float(line.split()[2])
            Redshift.append(z)
            SFR.append(sfrcc)
    plt.plot(Redshift, SFR, linestyle="-"  ,color=cbar[iout], label=simname_arr[iout])  
    plt.legend()
    middlename = middlename + "_" + simname_arr[iout]
    iout = iout + 1    

  Nanal = len(Redshift)
  Z_anal   =   []
  SFR_anal =   []

  for i in range(0, Nanal) :
    z   = Redshift[i]
    sfr = 0.015 * (1 + z)**2.7 / (1 + ((1+z)/2.9)**5.6)
    SFR_anal.append(sfr)
  
  plt.plot(Redshift, SFR_anal, linestyle="-"  ,color=cbar[iout+1], label="Madau, Dickinson")

  #imgname = "sfr" + middlename + ".png"  
  imgname = "sfr_cmp_1.png"
  print("Saving : ", imgname)
  plt.tight_layout()
  plt.savefig(imgname)


def prop_diffsq(simdir_1, simdir_2, outnum):
  outnum_char      = str(outnum).zfill(5)
  outdir_1      = simdir_1+'/output_' + outnum_char
  outdir_2      = simdir_2+'/output_' + outnum_char

  ds_1 = yt.load(outdir_1)
  ds_2 = yt.load(outdir_2)
  ad_1 = ds_1.all_data()
  ad_2 = ds_2.all_data()

  Z_1 = ds_1.current_redshift
  Z_2 = ds_2.current_redshift

  prop_1 = np.array(ad_1['deposit', 'DM_density'])
  prop_2 = np.array(ad_2['deposit', 'DM_density'])

  print("Data lengths : ", len(prop_1), len(prop_2))
  if( len(prop_1) == len(prop_2) and Z_1 == Z_2) :
    sum_sq = 0  
    for i in range(0, len(prop_1)):
      diff = prop_1[i] - prop_2[i]
      sum_sq = sum_sq + diff*diff
    print("Sum of squares of difference : ", sum_sq)  
  else : 
    print( len(prop_1) ,len(prop_2), Z_1, Z_2 )
    raise ValueError("Apples and oranges")



