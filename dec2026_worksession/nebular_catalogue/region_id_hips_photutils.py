'''
region_id_hips.py
Written by: Maren Cosens
Data: 11/03/26

Description: tool to run photutils segmentation routines on LVM Hips cutouts of Halpha in the Magellanic Clouds (compare to astrodendro)
(simplified version using portion of SMC for LVM working session)

Run as: region_id_hips_photutils.py
'''
##import packages
import os, copy, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from skimage.measure import find_contours
from matplotlib.collections import LineCollection
from photutils.background import Background2D, MedianBackground
from astropy.io import fits, ascii
import astropy.wcs as wcs
from astropy import units as u
from astropy.convolution import convolve
from photutils.segmentation import make_2dgaussian_kernel
from photutils.segmentation import detect_sources
from photutils.segmentation import deblend_sources

##read in data
hdu=fits.open('SMC_cutout.fits')
lvm_map=hdu[0].data
lvm_hdr=hdu[0].header
lvm_wcs=wcs.WCS(lvm_hdr)
#calculate region stats
lvm_min, lvm_mean, lvm_std, lvm_max = np.nanmin(lvm_map), np.nanmean(lvm_map), np.nanstd(lvm_map), np.nanmax(lvm_map)


#minimum radius
FWHM=7 #approximate to get things that look roughly HII region like (must be hole # and odd)
#star FWHM ~2.7 [pix], but results in just artifacts being picked up

bkg_estimator = MedianBackground()
bkg = Background2D(lvm_map, (5*FWHM, 5*FWHM), filter_size=(FWHM, FWHM), bkg_estimator=bkg_estimator)
data = lvm_map-bkg.background

threshold = 5 * bkg.background_rms

kernel = make_2dgaussian_kernel(FWHM, size=5)
convolved_data = convolve(data, kernel)

segment_map = detect_sources(convolved_data, threshold, npixels=int(FWHM**2*np.pi))
print(segment_map)

segment_map2 = deblend_sources(convolved_data, segment_map, npixels=int(FWHM**2*np.pi), nlevels=32, contrast=0.001, progress_bar=False)
print(segment_map2)

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12, 6))
ax1.imshow(lvm_map, origin='lower', norm=colors.LogNorm(vmin=np.nanmedian(lvm_map), vmax=np.nanmax(lvm_map)), interpolation='none')
ax1.set_title('Background-subtracted Data')
segment_map.imshow(ax=ax2)
ax2.set_title('Segmentation Image')
segment_map2.imshow(ax=ax3)
ax3.set_title('Deblended Segmentation Image')

fig2 = plt.figure('contours', figsize=(7.5,10))
ax1 = fig2.add_subplot(1,1,1, projection=wcs.WCS(lvm_hdr))
ax1.imshow(lvm_map, origin='lower', norm=colors.LogNorm(vmin=np.nanmedian(lvm_map), vmax=np.nanmax(lvm_map)), cmap='gist_gray', interpolation='none')
segment_map2.plot_patches(edgecolor='firebrick', lw=1.5)
ax1.set_xlabel("Right Ascension", fontsize=14)
ax1.set_ylabel("Declination", fontsize=14)
plt.savefig('lvm_hips_photutils_SMC_cutout.png', bbox_inches='tight')
plt.show()

##get mask from segmentation map -- save to fits file and calculate statistics to save to a catalog file
all_footprints=segment_map2.data #0=background, other numbers are region id
n_regions=segment_map2.nlabels
cat_tab=pd.DataFrame({'region': np.arange(n_regions)})

flux= np.zeros(len(cat_tab))
for i in range(n_regions):
    mask = all_footprints == i+1
    flux[i]=np.nansum(lvm_map[mask])
#add to dataframe
cat_tab['flux']=flux
cat_tab['area_exact']=segment_map2.areas
cat_tab['radius_eq'] = np.sqrt(cat_tab['area_exact']/np.pi)
cat_tab2=cat_tab.set_index('region')
cat_tab2.to_csv('photutils_catalog_SMC_cutout.txt', sep=' ')

#save footprint
h1=fits.PrimaryHDU(all_footprints)
hdu=fits.HDUList([h1])
hdu.writeto('photutils_footprints_SMC_cutout.fits', overwrite=True)