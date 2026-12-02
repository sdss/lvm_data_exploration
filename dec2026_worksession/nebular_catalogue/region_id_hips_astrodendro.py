'''
region_id_hips_astrodendro.py
Written by: Maren Cosens
Data: 5/16/26

Description: tool to run astrodendro on LVM Hips cutouts of Halpha in the Magellanic Clouds
(simplified version using portion of SMC for LVM working session)

Run as: region_id_hips_astrodendro.py
'''
##import packages
import os, copy, sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from skimage.measure import find_contours
from matplotlib.collections import LineCollection
from astrodendro import Dendrogram, pp_catalog
from astrodendro.analysis import PPStatistic
from astrodendro.scatter import Scatter
from astropy.io import fits, ascii
import astropy.wcs as wcs
from astropy import units as u

##read in data
hdu=fits.open('SMC_cutout.fits')
lvm_map=hdu[0].data
lvm_hdr=hdu[0].header
lvm_wcs=wcs.WCS(lvm_hdr)
#calculate region stats
lvm_min, lvm_mean, lvm_std, lvm_max = np.nanmin(lvm_map), np.nanmean(lvm_map), np.nanstd(lvm_map), np.nanmax(lvm_map)

##custom functions to define limits for finding clumps
#minimum radius
FWHM=2.7#star FWHM ~2.7 [pix]
def min_r(structure, index=None, value=None):
    s=PPStatistic(structure)
    r=np.sqrt(s.area_ellipse.value/np.pi)   #using half-light radius from ellipse fitted to contour
    return 2*r > FWHM

#run through astrodendro
d = Dendrogram.compute(lvm_map, min_value=lvm_mean, min_delta=lvm_std, wcs=lvm_wcs, verbose=True, is_independent=(min_r)) 
#note: this will give slightly different results than the original dendrogram run on the full SMC map, since the cutout mean and standard deviation are different from the full map, but this should be fine for the purposes of this exercise

#generate/save catalogs
metadata = {}
metadata['data_unit']=u.Jy # erg/s not supported yet (1e-16*u.erg / u.s /u.cm**2)
cat = pp_catalog(d, metadata)
cat_leaves=pp_catalog(d.leaves, metadata)
cat.pprint(show_unit=True, max_lines=10)
#use to check functionality; skip to re-run with no change
#plot dendrogram results
dv = d.viewer()
ds = Scatter(d, dv.hub, cat, 'radius', 'flux')
ds.set_loglog()

#save dendrogram and catalogs
ascii.write(cat, 'dendro_catalog_SMC_cutout.txt', overwrite=True)
ascii.write(cat_leaves, 'dendro_leaves_catalog_SMC_cutout.txt', overwrite=True)
d.save_to('dendrogram_hips_SMC_cutout.fits')

##create mask for leaf contours
mask_leaves = np.zeros(lvm_map.shape, dtype=bool)
for leaf in d.leaves:
    mask_leaves = mask_leaves | leaf.get_mask()
c_mask_leaves=mask_leaves.astype(int)
#line collection for all contours
contours = []
for s in d.all_structures:
    mask = s.get_mask().astype(np.uint8)
    #if mask.sum() < 10:
    #    continue
    for c in find_contours(mask, 0.5):
        contours.append(c[:, ::-1])

##plot all structures and leaves only
fig=plt.figure('dendrogram regions', figsize=(15,10))
ax=plt.subplot(1,2,1, projection=lvm_wcs)
ax.set_title('All structures', fontsize=16)
im=ax.imshow(lvm_map, origin='lower', norm=colors.LogNorm(vmin=lvm_mean/10, vmax=lvm_max/10), cmap='gist_grey', interpolation='none') 
p=d.plotter()
#contour for each structure
lc = LineCollection(contours, colors='khaki', linewidths=0.5)
ax.add_collection(lc)
#emphasize leaves
ax.contour(c_mask_leaves, levels=1, colors='firebrick')
ax.set_xlabel("Right Ascension", fontsize=14)
ax.set_ylabel("Declination", fontsize=14)
ax2=plt.subplot(1,2,2, projection=lvm_wcs)
ax2.set_title('Leaves', fontsize=16)
im2=ax2.imshow(lvm_map, origin='lower', norm=colors.LogNorm(vmin=lvm_mean/10, vmax=lvm_max/10), cmap='gist_grey', interpolation='none') 
#emphasize leaves
ax2.contour(c_mask_leaves, levels=1, colors='firebrick')
ax2.set_xlabel("Right Ascension", fontsize=14)
ax2.set_ylabel("Declination", fontsize=14)
plt.tight_layout()
plt.savefig('lvm_hips_astrodendro_SMC_cutout.png', bbox_inches='tight')
plt.show()