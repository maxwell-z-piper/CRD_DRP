When testing the reduction, we found there were a few patches we needed to do to KSkyWizard and KcwiKit in order to have it run correctly.

# KSkyWizard

Copy `patches/utils.py` into the installed KSkyWizard package directory. For my Apple Silicon environment, this destination is `/Users/maxpiper/miniforge3-arm64/envs/kskywizard/lib/python3.11/site-packages/kskywizard/utils.py`.

PypeIt looks up the standard-star spectrum by sky coordinates. When PypeIt cannot find an archival match, as with Feige 24 in my installation, the patch retries with a cubic Legendre continuum and the same Maunakea atmospheric grid. The fallback uses the wavelengths selected in KSkyWizard and writes the usual `*_tellmodel.fits` and `*_tellcorr.fits` files. KSkyWizard expands `~` in the configured grid path before passing it to PypeIt.

$$
F_{\rm obs} \approx P(\lambda)T(\lambda),
$$

where

$$ 
P(\lambda) = \text{smooth polynomial approximation to the star's intrinsic continuum;}
$$
$$
T(\lambda) = \text{atmospheric transmission drawn from/fitted using the Maunakea TelFit grid.}
$$

# KcwiKit
This file lives in `/Users/maxpiper/miniforge3-arm64/envs/kcwikit/lib/python3.12/site-packages/kcwikit/kcwi/kcwi.py`. The patch is geared at making sure bad pixels are correctly masked. We found that when it tries to convert NaN -> int, instead of it being 0 it gets assigned to -2147483648, which then results in enormously negative normalized flux values for those specific pixels, even after stacking.

The patch does the following: it first converts all Nan -> 0, then does the int conversion step. The 0 is important here because during the kcwi_stack() procedure, pixels assigned 0 are flagged as invalid, therefore they do not get passed to be stacked. This is the original intention of the script, and it seems that this bug with NumPy was causing the error.

# Installation

In order for these to be used, you must replace the ```utils.py``` and ```kcwi.py``` files in their respective directories. It may be a good idea to duplicate the file currently there so as to preserve the pre-patch state.
