'''
compare_id_methods.py
Written by Maren Cosens
Date: 10/29/26

Description: Compare the HII regions identified in LVM data with astrodendro, photutils, and PyHIIPhot
'''
##import packages
import os, copy, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib.lines import Line2D
from astrodendro import Dendrogram
from astropy.io import fits, ascii
import astropy.wcs as wcs

##read in catalogs from each and plot statistics of regions identified
dendro_cat=pd.read_table('dendro_leaves_catalog_SMC_cutout.txt', sep=' ')
photutils_cat=pd.read_table('photutils_catalog_SMC_cutout.txt', sep=' ') 
hiiphot_cat=pd.read_table('pyhiiphot_catalog_SMC_cutout.txt', sep=' ')
lvm_deg_pix=0.0012941861931386

def log_hist_bins(*arrays, num_bins=20):
    values = np.concatenate([np.asarray(array).ravel() for array in arrays])
    values = values[np.isfinite(values) & (values > 0)]
    return np.logspace(np.log10(values.min()), np.log10(values.max()), num_bins + 1)

##comparison plots
#histograms of sizes, Ha flux, surface brightness
plt.figure(figsize=(12,5))
plt.subplot(1,3,1)
dendro_rad=dendro_cat['radius']*lvm_deg_pix*60*60
hiiphot_rad=hiiphot_cat['equiv_radius_pix']*lvm_deg_pix*60*60
photutils_rad=photutils_cat['radius_eq']*lvm_deg_pix*60*60
size_bins=log_hist_bins(dendro_rad, hiiphot_rad, photutils_rad)
plt.hist(dendro_rad, bins=size_bins, alpha=0.5, label='astrodendro', color='blue')
plt.hist(hiiphot_rad, bins=size_bins, alpha=0.5, label='pyhiiphot', color='orange')
plt.hist(photutils_rad, bins=size_bins, alpha=0.5, label='photutils', color='magenta')
plt.xscale('log')
plt.xlabel('Radius [Arcseconds]', fontsize=14)
plt.ylabel('N Structures', fontsize=14)
plt.legend()
plt.subplot(1,3,2)
dendro_flux = dendro_cat['flux']*1e-16
hiiphot_flux = hiiphot_cat['flux']*1e-16
photutils_flux = photutils_cat['flux']*1e-16
flux_bins = log_hist_bins(dendro_flux, hiiphot_flux, photutils_flux)
plt.hist(dendro_flux, bins=flux_bins, alpha=0.5, label='astrodendro', color='blue')
plt.hist(hiiphot_flux, bins=flux_bins, alpha=0.5, label='pyhiiphot', color='orange')
plt.hist(photutils_flux, bins=flux_bins, alpha=0.5, label='photutils', color='magenta')
plt.xlabel('Halpha Flux [erg/s/cm^2]')
plt.xscale('log')
plt.legend()
plt.subplot(1,3,3)
dendro_surface_brightness = dendro_flux/(4*np.pi*dendro_rad**2)
hiiphot_surface_brightness = hiiphot_flux/(4*np.pi*hiiphot_rad**2)
photutils_surface_brightness = photutils_flux/(4*np.pi*photutils_rad**2)
surface_brightness_bins = log_hist_bins(dendro_surface_brightness, hiiphot_surface_brightness, photutils_surface_brightness)
plt.hist(dendro_surface_brightness, bins=surface_brightness_bins, alpha=0.5, label='astrodendro', color='blue')
plt.hist(hiiphot_surface_brightness, bins=surface_brightness_bins, alpha=0.5, label='pyhiiphot', color='orange')
plt.hist(photutils_surface_brightness, bins=surface_brightness_bins, alpha=0.5, label='photutils', color='magenta')
plt.xlabel('Halpha Surface Brightness [erg/s/cm^2/arcsecond^2]')
plt.xscale('log')
plt.legend()
plt.suptitle(f'{len(dendro_cat)} astrodendro leaves, {len(hiiphot_cat)} PyHIIPhot structures, {len(photutils_cat)} Photutils segments', fontsize=14)
plt.tight_layout()
plt.savefig('region_method_comparison_stats_SMC.png', bbox_inches='tight')
plt.show()

plt.figure('size luminosity', figsize=(8,5))
plt.plot(dendro_rad, dendro_flux, '.b', markersize=8, alpha=0.5, label='astrodendro')
plt.plot(hiiphot_rad, hiiphot_flux, '.', c='orange', markersize=8, alpha=0.5, label='pyhiiphot')
plt.plot(photutils_rad, photutils_flux, '.m', markersize=8, alpha=0.5, label='photutils')
plt.xlabel('Radius [Arcseconds]', fontsize=14)
plt.ylabel('Halpha Flux [erg/s/cm^2]', fontsize=14)
plt.xscale('log')
plt.yscale('log')
plt.legend()
plt.tight_layout()
plt.savefig('region_method_comparison_sizelum_SMC.png', bbox_inches='tight')
plt.show()

print("compared catalog properties")

##overplot footprints
lvm_hdu=fits.open('SMC_cutout.fits')
lvm_map=lvm_hdu[0].data
lvm_hdr=lvm_hdu[0].header
del lvm_hdu
print("read in LVM image")
lvm_mean, lvm_max = np.nanmean(lvm_map), np.nanmax(lvm_map)

#mask to plot astrodendro leaves all at once
d_lvm=Dendrogram.load_from(f'dendrogram_hips_SMC_cutout.fits')
dendro_mask = np.zeros(lvm_map.shape, dtype=bool)
for leaf in d_lvm.leaves:
    dendro_mask = dendro_mask | leaf.get_mask()
c_dendro=dendro_mask.astype(int)
print("generated masks for astrodendro leaves")
#read in map from pyhiiphot
hdu_hiiphot=fits.open('pyhiiphot_footprints_SMC_cutout.fits')
seed_map=hdu_hiiphot['SEED_MAP'].data
print('read in pyhiiphot mask')
#read in map from photutils
hdu_photutils=fits.open('photutils_footprints_SMC_cutout.fits')
segment_map=hdu_photutils[0].data
print('read in photutils mask')

fig=plt.figure('region maps', figsize=(10,10))
ax=plt.subplot(1,1,1, projection=wcs.WCS(lvm_hdr))
im=ax.imshow(lvm_map, origin='lower', norm=colors.LogNorm(vmin=lvm_mean/10, vmax=lvm_max/10), cmap='gist_grey', interpolation='none') 
ax.contour(c_dendro, levels=1, colors='blue', alpha=0.5)
ax.contour(seed_map, levels=1, colors='orange', alpha=0.5)
ax.contour(segment_map, levels=1, colors='magenta', alpha=0.5)
ax.set_xlabel("Right Ascension", fontsize=14)
ax.set_ylabel("Declination", fontsize=14)
legend_handles = [
    Line2D([0], [0], color='blue', alpha=0.5, label='astrodendro'),
    Line2D([0], [0], color='orange', alpha=0.5, label='pyhiiphot'),
    Line2D([0], [0], color='magenta', alpha=0.5, label='photutils')
]
ax.legend(handles=legend_handles)
plt.savefig('region_method_comparison_SMC.png', bbox_inches='tight')
plt.show()