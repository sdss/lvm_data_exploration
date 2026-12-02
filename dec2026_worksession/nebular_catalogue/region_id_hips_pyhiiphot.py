'''
region_id_pyhiiphot.py
Written by: Maren Cosens
Data: 10/30/26

Description: tool to run PyHIIPhot on LVM Hips cutouts of Halpha in the Magellanic Clouds
(simplified version using portion of SMC for LVM working session)

Run as: region_id_pyhiiphot.py
Run in environment which uses Python 3.14 or later with pyhiiphot installed
'''
##import packages
import os, copy, sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
#from skimage.measure import find_contours
#from matplotlib.collections import LineCollection
from astropy.io import fits, ascii
import astropy.wcs as wcs
from astropy import units as u
from pyhiiphot import hiiphot_ifs

##read in data
hdu=fits.open('SMC_cutout.fits')
lvm_map=hdu[0].data #[1e-17erg/s/cm^2/arcsec^] (LVM data are in units 1e-16 erg/s/cm^2/arcsec^2, but needed in 1e-17)
lvm_hdr=hdu[0].header
lvm_wcs=wcs.WCS(lvm_hdr)
#calculate region stats
lvm_min, lvm_mean, lvm_std, lvm_max = np.nanmin(lvm_map), np.nanmean(lvm_map), np.nanstd(lvm_map), np.nanmax(lvm_map)

#psf of image
FWHM=2.7#star FWHM ~2.7 [pix]

#pyhiiphot requires an error map --- this is not produced from LVMVis so set to all pixels = NaN for this test
lvm_err =np.full(lvm_map.shape, fill_value=np.nan)

##run PyHIIPhot
#try various values for termgrad to see impact on contours
results = hiiphot_ifs(line_image=lvm_map,line_image_err=lvm_err,dist_mpc=0.06,skysig=lvm_mean,termgrad=10,scale=4.7,psf_fwhm_pix=FWHM,sigma_find=3.0,size_max_pc=500.0,footprint_lev=0.2,seed_lev=0.5,f_remain_crit=0.9,rho_crit=0.25,nii_percent=0.0,verbose=True,grow=True,n_smooth_iter=None,sn_min=None,find_on_sn=False,estimate_background=False,faint_ha_max=1.0,valid_mask=None,phangs_v2=False) 
'''returns HIIPhotResult with structure 
    grow_map: np.ndarray
    seed_map: np.ndarray
    footprint_map: np.ndarray
    catalog: Table
    pc_pix: float
    params: dict = field(default_factory=dict)'''

##save results to files (based on format)
#save catalog to text file (match astrodendro and photutils)
cat=results.catalog #access catalog to save table to file
#save footprints to multi-extension fits file
footprint=results.footprint_map #footprint for plotting contours
seed_map=results.seed_map #seed locations for plotting
grow_map=results.grow_map
params_dict=results.params

##get flux within footprints to compare to astrodendro
flux=np.zeros(len(cat))
for i in range(len(cat)):
    mask = seed_map == i+1
    flux[i]=np.nansum(lvm_map[mask])*10 #factor of 10 to get back to same units as map
cat['flux']=flux
ascii.write(cat, 'pyhiiphot_catalog_SMC_cutout.txt', overwrite=True)
h1=fits.PrimaryHDU(footprint)
hdr=h1.header
#convert params_dict to header and update h1
for key in params_dict.keys():
    hdr[str(key)]=params_dict[key] #figure out how to set this up to have the name be they header key and the value the entry
h2=fits.ImageHDU(seed_map, name='Seed_map')
h3=fits.ImageHDU(grow_map, name='Grow_map')
hdul=fits.HDUList([h1,h2,h3])
hdul.writeto('pyhiiphot_footprints_SMC_cutout.fits', overwrite=True)

##update from version using photutils
fig = plt.figure('contours', figsize=(7.5,7.5))
ax = fig.add_subplot(1,1,1, projection=wcs.WCS(lvm_hdr))
ax.imshow(lvm_map, origin='lower', norm=colors.LogNorm(vmin=np.nanmedian(lvm_map), vmax=np.nanmax(lvm_map)), cmap='gist_gray', interpolation='none')
ax.contour(footprint, levels=[0.5], colors='firebrick')
ax.contour(seed_map, levels=[0.5], colors='tab:blue')
#ax.contour(grow_map, levels=[0.5], colors='yellow')
ax.set_xlabel("Right Ascension", fontsize=14)
ax.set_ylabel("Declination", fontsize=14)
plt.savefig('lvm_hips_pyhiiphot_SMC_cutout.png', bbox_inches='tight')
plt.show()
