'''
region_id_demcels_astrodendro.py
Written by: Maren Cosens
Data: 8/26/26

Description: run astrodendro on DeMCELS Halpha images to identify seeds for nebula in magellanic clouds. These seeds will later be used with LVM data to define region boundaries and extract integrated spectra (to be done in a separate script)
(simplified version using portion of SMC for LVM working session)

Run as: region_id_demcels_astrodendro.py
'''
##import packages
import os, copy, sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from astrodendro import Dendrogram, pp_catalog
from astrodendro.analysis import PPStatistic
from astrodendro.scatter import Scatter
from astropy.io import fits, ascii
import astropy.wcs as wcs
from astropy import units as u
from skimage.measure import find_contours
from matplotlib.collections import LineCollection

##read in data
hdu=fits.open('SMC_cutout_demcels.fits')
dem_map=hdu[0].data
dem_hdr=hdu[0].header
dem_wcs=wcs.WCS(dem_hdr)
#calculate region stats
dem_min, dem_mean, dem_std, dem_max = np.nanmin(dem_map), np.nanmean(dem_map), np.nanstd(dem_map), np.nanmax(dem_map)

##custom functions to define limits for finding clumps
#minimum radius
FWHM_DeMCELS=25
def min_r_demcels(structure, index=None, value=None):
    s=PPStatistic(structure)
    r=np.sqrt(s.area_ellipse.value/np.pi)   #using half-light radius from ellipse fitted to contour
    return 2*r > FWHM_DeMCELS

#run through astrodendro
d_demcels = Dendrogram.compute(dem_map, min_value=dem_mean, min_delta=dem_std, wcs=wcs.WCS(dem_hdr), verbose=True, is_independent=(min_r_demcels))

#generate/save catalogs
metadata = {}
metadata['data_unit']=u.Jy # erg/s not supported yet (1e-16*u.erg / u.s /u.cm**2)
cat_demcels = pp_catalog(d_demcels, metadata)
cat_leaves_demcels=pp_catalog(d_demcels.leaves, metadata)
cat_demcels.pprint(show_unit=True, max_lines=10)
#use to check functionality; skip to re-run with no change
#plot dendrogram results
dv_demcels = d_demcels.viewer()
ds_demcels = Scatter(d_demcels, dv_demcels.hub, cat_demcels, 'radius', 'flux')
ds_demcels.set_loglog()
dv_demcels.show()
d_demcels.save_to('dendrogram_demcels_SMC_cutout.fits')

##create mask for leaf contours
mask_leaves = np.zeros(dem_map.shape, dtype=bool)
for leaf in d_demcels.leaves:
    mask_leaves = mask_leaves | leaf.get_mask()
c_mask_leaves=mask_leaves.astype(int)
#line collection for all contours
contours = []
for s in d_demcels.all_structures:
    mask = s.get_mask().astype(np.uint8)
    #if mask.sum() < 10:
    #    continue
    for c in find_contours(mask, 0.5):
        contours.append(c[:, ::-1])

##plot all structures and leaves only
fig=plt.figure('dendrogram regions', figsize=(15,10))
ax=plt.subplot(1,2,1, projection=wcs.WCS(dem_hdr))
ax.set_title('All structures', fontsize=16)
im=ax.imshow(dem_map, origin='lower', norm=colors.LogNorm(vmin=dem_mean/10, vmax=dem_max/10), cmap='gist_grey', interpolation='none') 
p=d_demcels.plotter()
#contour for each structure
lc = LineCollection(contours, colors='khaki', linewidths=0.5)
ax.add_collection(lc) #works, but so many contours it's hard to parse...
#emphasize leaves
ax.contour(c_mask_leaves, levels=1, colors='firebrick')
ax.set_xlabel("Right Ascension", fontsize=14)
ax.set_ylabel("Declination", fontsize=14)
ax2=plt.subplot(1,2,2, projection=wcs.WCS(dem_hdr))
ax2.set_title('Leaves', fontsize=16)
im2=ax2.imshow(dem_map, origin='lower', norm=colors.LogNorm(vmin=dem_mean/10, vmax=dem_max/10), cmap='gist_grey', interpolation='none') 
#emphasize leaves
ax2.contour(c_mask_leaves, levels=1, colors='firebrick')
ax2.set_xlabel("Right Ascension", fontsize=14)
ax2.set_ylabel("Declination", fontsize=14)
plt.tight_layout()
plt.savefig('demcels_astrodendro_SMC_cutout.png', bbox_inches='tight')
plt.show()