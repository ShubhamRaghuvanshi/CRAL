2585d2584
<  
2674d2672
< 
2700c2698,2699
<            chi_tr   = psn_tr**2d0 / (2d0 * num_sn**2d0 * (E_SNII/msun2g/km2cm**2d0) * M_SN_var * f_ESN)
---
>            chi_tr   = psn_tr**2d0 / (2d0 * num_sn*(1d51/msun2g/km2cm**2d0) * M_SN_var * f_ESN)
>            !chi_tr   = psn_tr**2d0 / (2d0 * num_sn**2d0 * (E_SNII/msun2g/km2cm**2d0) * M_SN_var * f_ESN)
2706c2705,2706
<            vload_rad = dsqrt(2d0*f_ESN*E_SNII*(1d0+f_w_crit)/(M_SN_var*msun2g))/scale_v/(1d0+f_w_cell)/f_LOAD/f_PCAN
---
>            vload_rad = dsqrt(2d0*f_ESN*nSN(i)*E_SNII*(1d0+f_w_crit)/(M_SN_var*msun2g))/scale_v/(1d0+f_w_cell)/f_LOAD/f_PCAN
>            !vload_rad = dsqrt(2d0*f_ESN*E_SNII*(1d0+f_w_crit)/(M_SN_var*msun2g))/scale_v/(1d0+f_w_cell)/f_LOAD/f_PCAN
2716c2716,2717
<               vload = dsqrt(2d0*f_esn2*E_SNII/(1d0+f_w_cell)/(M_SN_var*msun2g))/scale_v/f_LOAD
---
>               vload = dsqrt(2d0*f_esn2*nSN(i)*E_SNII/(1d0+f_w_cell)/(M_SN_var*msun2g))/scale_v/f_LOAD
>               !vload = dsqrt(2d0*f_esn2*E_SNII/(1d0+f_w_cell)/(M_SN_var*msun2g))/scale_v/f_LOAD
3014c3015
<   real(dp)::num_sn,vload,Zdepen=1d0,vol_nei,dm_ejecta
---
>   real(dp)::num_sn,vload,Zdepen=1d0,vol_nei,dm_ejecta, nSN_i
3213c3214,3215
<      num_sn     = SNrecv(11,i) * (E_SNII/1d51) ! doesn't have to be an integer
---
>      !num_sn     = SNrecv(11,i) * (E_SNII/1d51) ! doesn't have to be an integer
>      nSN_i     = SNrecv(11,i) ! doesn't have to be an integer
3217c3219
< 
---
>      num_sn = nSN_i * (E_SNII/1d51)
3259c3261,3262
<            chi_tr   = psn_tr**2d0 / (2d0 * num_sn**2d0 * (E_SNII/msun2g/km2cm**2d0) * M_SN_var * f_ESN)
---
>            chi_tr   = psn_tr**2d0 / (2d0 * num_sn*(1d51/msun2g/km2cm**2d0) * M_SN_var * f_ESN)
>            !chi_tr   = psn_tr**2d0 / (2d0 * num_sn**2d0 * (E_SNII/msun2g/km2cm**2d0) * M_SN_var * f_ESN)
3266c3269,3270
<            vload_rad = dsqrt(2d0*f_ESN*E_SNII*(1d0+f_w_crit)/(M_SN_var*msun2g))/(1d0+f_w_cell)/scale_v/f_LOAD/f_PCAN
---
>            vload_rad = dsqrt(2d0*f_ESN*nSN_i*E_SNII*(1d0+f_w_crit)/(M_SN_var*msun2g))/(1d0+f_w_cell)/scale_v/f_LOAD/f_PCAN
>            !vload_rad = dsqrt(2d0*f_ESN*E_SNII*(1d0+f_w_crit)/(M_SN_var*msun2g))/(1d0+f_w_cell)/scale_v/f_LOAD/f_PCAN
3272c3276
<               vload = dsqrt(2d0*f_esn2*E_SNII/(1d0+f_w_cell)/(M_SN_var*msun2g))/scale_v/f_LOAD
---
>               vload = dsqrt(2d0*f_esn2*nSN_i*E_SNII/(1d0+f_w_cell)/(M_SN_var*msun2g))/scale_v/f_LOAD
