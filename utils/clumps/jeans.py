
import math 

#constants
pi        = 3.14159265
Mpc       = 3.0856e24 #cm
Msun      = 1.988e33 #g
G_cgs     = 6.674e-8
mH        = 1.6735575e-24
X         = 0.76 
kB        = 1.3806e-16
h         = 0.703100835997471
mH        = mH/X

#simulation parameters
levelmin = 7
nlevelmax = 15
nlevelmax_current = levelmin + 3
jfac  = 8.0
Lbox = 10.0
mtotgrid =  (7.65954e+13)/h
mstar = 100000.0


z = 19.0
aexp = 1.0/(1.0 + z)

for itr in range(0, 10) :
  if(  aexp >  pow(4.0, 1.0/3.0) * pow(2.0,nlevelmax_current- nlevelmax)) :
    nlevelmax_current = nlevelmax_current + 1
  else :
    print(itr, "  ^found nlevelmax_current^ ")
    break  

print("nlevelmax_current :", nlevelmax_current)

#jeans dens
cv = 5.0/2.0
cs_sq = math.sqrt(cv*kB*T/mH)
dx = 
rho_jeans = jfac*jfac*pi*cs_sq/(G_cgs)


'''
n_star = 5.0
T      = 10000.0
jfac  = 8.0
Lbox = 10.0
mtotgrid =  (7.65954e+13)/h
mstar = 100000.0

z = 12.0
aexp = 1.0/(1.0+z)
aexp = 7.612E-02
print(1.0/aexp - 1.0)


rho_star = n_star*mH
cv = 5.0/2.0
cs = math.sqrt(cv*kB*T/mH)

dx_jeans = math.sqrt(pi*cs*cs/(rho_star*G_cgs))
dx_cell_max_cgs = jfac*dx_jeans
m_cell = aexp*aexp*aexp*rho_star*dx_cell_max_cgs*dx_cell_max_cgs*dx_cell_max_cgs/Msun

twoto_ilevel = (Lbox*Mpc/h) / dx_cell_max_cgs
ilevel = math.log(twoto_ilevel) / math.log(2.0)

print(ilevel)
print(0.1*m_cell/mtotgrid, m_cell/mstar)


levelmin                        = 7
levelmax                        = 12
Nx                              = 2**levelmin
fac                             = 2**(levelmax - levelmin)

boxlength                       = 10.0 #h^-1 mpcc
dx_cell                         = boxlength/Nx
dx_cell_levelmax                = dx_cell/fac

# redshift 
Z                               = 11.9
aexp                            = 1.0/(1.0+Z)

# smallest cell
dx_cell_levelmax_physical_cgs   = aexp*dx_cell_levelmax*Mpc/h

dxmin                           = dx_cell_levelmax_physical_cgs

#Jeans calculation 
T                               = 10000.0
ktotwothirds                    = (5.0*kB/(G_cgs*mH)) * pow(3.0/(4.0*pi), 3)
ktoonethird                     = math.sqrt(ktotwothirds)
rho_Jeans_cgs                   = ktotwothirds*T/(dxmin*dxmin)
n_Jeans_cgs                     = rho_Jeans_cgs/mH

M_cell                         = n_Jeans_cgs*mH*dxmin*dxmin*dxmin/Msun
Mstar_sim                      = 7.41e6 * M_cell / (7.02e5)


print("To form stars at level", levelmax + 1 , "nsink > " "{:e}".format(n_Jeans_cgs * 7.41e6/7.02e5 )   )

print("rho_Jeans_cgs =", "{:e}".format(rho_Jeans_cgs)   )
print("n_Jeans_cgs(n_star min) =", "{:e}".format(n_Jeans_cgs)   )
print("M_cell (SSP)=", "{:e}".format(M_cell), "Msun"   )

print("Mstar_sim (SSP)=", "{:e}".format(Mstar_sim), "Msun"   )

print("\n")
print("^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n")

n_star = 5.0
adx    = math.sqrt( ktotwothirds*T/(n_star*mH) )
dx_cell_levelmax_cgs = dx_cell_levelmax*Mpc/h

aexp = adx/dx_cell_levelmax_cgs
Z = 1.0/aexp - 1.0

Zstar  = Z
astar  = 1.0/(1.0 + Zstar )
Mstar  = n_star * mH * dx_cell_levelmax_cgs * dx_cell_levelmax_cgs * dx_cell_levelmax_cgs * astar * astar * astar /Msun



print(" Zstar <=", Z)
print(" Mstar >=", "{:e}".format(Mstar), "Msun"   )
'''