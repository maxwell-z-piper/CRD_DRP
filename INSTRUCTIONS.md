# CRD_DRP: Counter-Rotating Disk Galaxy Data Reduction Pipeline
The below steps outline the required reduction steps to take raw KCWI BL and RH3 data and create the necessary products to run the CRD_DAP: Counter-Rotating Disk Galaxy Data Analysis Pipeline. Both the CRD_DRP and CRD_DAP make up PEDAL: **P**ip**E**line for **D**ata **A**na**L**ysis of Counter-Rotating Disk Galaxies.

Before beginning, ensure the following:
- Conda Environments: We will need three conda environments to run [kcwidrp](https://github.com/Keck-DataReductionPipelines/KCWI_DRP), [kskywizard](https://github.com/zhuyunz/KSkyWizard/tree/main), and [kcwikit](https://github.com/yuguangchen1/KcwiKit). For information on how to initialize these and clone their repos, see the above links.
- Patches: There are two patches needed, one for KSkyWizard and one for KcwiKit. The specific alterations and installation steps are described in `.../CRD_DRP/patches/README.md`. 

Happy data reduction!

---
---


To begin, we need a specific fork of the kcwidrp. Clone it, then activate the kcwidrp conda env and install it in that environment:
```bash
git clone --branch KCWIKit https://github.com/yuguangchen1/KCWI_DRP.git "$HOME/KCWI_DRP_KCWIKit"
git -C "$HOME/KCWI_DRP_KCWIKit" checkout d4afbd0
conda activate kcwidrp
python -m pip install "setuptools==79.0.1" wheel "regions==0.11" colorcet
touch "$HOME/KcwiKit/kcwikit/__init__.py"
python -m pip install --no-build-isolation --no-deps "$HOME/KCWI_DRP_KCWIKit" "$HOME/KcwiKit"
```
Run the following commands to check that the correct forks are installed:
```bash
rehash
reduce_kcwi --help | grep -- '--stage'
command -v kcwi_gen_log kcrm_group_frames kcrm_create_crmsk kcwi_combinestd
```
This should output:
```bash
-st STAGE, --stage STAGE
/Users/maxpiper/miniforge3-arm64/envs/kcwidrp/bin/kcwi_gen_log
/Users/maxpiper/miniforge3-arm64/envs/kcwidrp/bin/kcrm_group_frames
/Users/maxpiper/miniforge3-arm64/envs/kcwidrp/bin/kcrm_create_crmsk
/Users/maxpiper/miniforge3-arm64/envs/kcwidrp/bin/kcwi_combinestd
```
We are now ready to truly begin!

---
---
<h1 align="center"> RED ARM REDUCTION </h1>

---
---
In kcwidrp conda env, cd to where data are stored. Make sure to copy `kcwi.cfg` into this directory. Run:	
```bash
conda activate kcwidrp
cd /Users/maxpiper/CRD_DAP/data
reduce_kcwi -r -f kr*.fits -g -c kcwi.cfg -st ff
```

Ensure everything ran successfully and geometry .fits files were created (posmap, wavemap, slicemap, geom.pkl). Run:	
```bash
kcwi_gen_log <night>.log -f kr*.fits
```

Make sure the `<night>.log` is in the data directory. Run:	
```bash
kcrm_group_frames <night>.log kcrm_<night>.json -c -d -i
```
*Note that IPython needs to be installed for the above command*

Open the created `kcrm_<night>.json` file and remove everything that has to do with the standard star observations. Also ensure that the remaining science exposure have multiple .fits for each exposure length - having only a single exposure will not work. Run:	
```bash
kcrm_create_crmsk kcrm_<night>.json
```

Go back to the `kcwir.proc` table and remove all of the science frames that had a crmsk made for it (these science frames are the leftover entries in `kcrm_<night>.json`, aka all of your red science frames). Then rerun the DRP to the end of cube creation to recover masked pixels. Run:	
```bash
reduce_kcwi -r -f kr241226_00XX[X-X].fits -g -c kcwi.cfg -st 2 -k
```
*Note that 0XX[X-X] refers to spanning over which red frames you're reducing ad just created crmsk for (the files in `kcrm_<night>.json`).*

Go back to the `kcwir.proc` and delete the science frame entries **AND** delete the standard star entries. Now, we have to do the standard star WITHOUT the -k to make the invsens file. We will run stage 2 and 3 of the pipeline in a row for only the standard star frames. Run:	
```bash
reduce_kcwi -r -f kr241226_00XX[X-X].fits -g -c kcwi.cfg -st 2
```
where 00XX[X-X] is for the **standard star** frames (*Note if this spans a new tens digit, you need to use 00X{XX, XX, XX}*). Open `kcwir.proc` and delete the standard star entries **AND** sky entries. Run:	
```bash
reduce_kcwi -r -f kr241226_00XX[X-X].fits -g -c kcwi.cfg -st 3
```

This creates multiple invsens files, one for each standard star exposure. We only need a single one for KSkyWizard, this we will choose the 'best'.  Then, we will check and compare each one before we choose which to use. Run:	
```bash
python /Users/maxpiper/CRD_DRP/compare_standard_invsens.py redux/kr241226_00XXX_invsens.fits redux/kr241226_00XXX_invsens.fits redux/kr241226_00XXX_invsens.fits
```

Note the one with the lowest QC score, but also check the created plots to confirm. If everything looks decent, choose the one with the lowest QC score. **Keep a note of which file that is.**

We will SKIP the collapse, flatten, and med filter stage as we are going to let KSkyWizard do the sky subtraction. Then proceed to stage 3 for the science images with the -k keyword. Run:	
```bash
reduce_kcwi -r -f kr241226_00XX[X-X].fits -g -c kcwi.cfg -st 3 -k
```
where 00XX[X-X] is for the **science frames**.

At this point, we will take the icubed files and run through KSkyWizard to do the sky-subtraction and telluric-correction. To start, ensure the processing.cfg file (located at /Users/maxpiper/miniforge3-arm64/envs/kskywizard/lib/python3.11/site-packages/kskywizard) has the correct telgridfile directory (this should be /Users/maxpiper/.pypeit/cache/download/url/5f17ecc1fcc921d6ec01e18d931ec2f8/contents after our edits). We then need the kskywizard env to be activated and then open the kskywizard gui. Run:	
```bash
conda deactivate
conda activate kskywizard
kskywizard
```

---
---
**Attention**: if the above fails citing a _tkinter installation issue, it is likely your conda env did not choose a build with this installed. To confirm, run:
```bash
python -m tkinter
```
If you get a NoModuleError, we need to install tkinter into the existing conda env. Run:
```bash
conda activate kskywizard

tk_source=$(mktemp -d)
conda create --prefix "$tk_source/python" --override-channels -c defaults \
  "python=3.11.18=h478e877_0" &&
cp "$tk_source/python/lib/python3.11/lib-dynload/_tkinter.cpython-311-darwin.so" \
  "$CONDA_PREFIX/lib/python3.11/lib-dynload/"

python -m tkinter
```
This downloads the known Apple Silicon Python 3.11 build into a separate temporary environment and copies its `_tkinter` module into the active KSkyWizard environment. If successful, a small window will open. Close this and now continue.

---
---

From this gui, we need to set the input directory to be where the .icubed files and the best invsens file live. Set the output directory somewhere you will remember, as this is where we will take the corrected cubes and stack them with KcwiKit. Then, select 'Open DRP invsens' and select the file established earlier. We want to exclude any obvious emission or absorption lines that are very sharply peaked and that typically correspond to known elemental wavelengths (like Ha 6564). Hit 'e' on two points on either side of the peak to get rid of. When finished, hit 'f' to re-fit the sensitivity.

Once happy with the cyan line's fit, hit 't' to generate the telluric correction model. This will take a bit and the gui will freeze, so wait until the output updates. Inspect the royal blue line, especially over the regions that have the dark green x's selected for telluric fitting. It's normal for it to follow the sharp spikes that we masked earlier. Once happy, press 'Save updated invsens'.

Now onto sky subtraction. Switch to the 'Science' tab. Enter in the first science frame number, hit enter with the cursor still in that box, and if it's the first time analyzing it, hit 'Load DRP Cube', 'Save Cropped Cube', then 'Load Cropped Cube'. Enter in the target redshift so we can see the spectral lines overlayed. If you are using an off-field sky frame, enter in that frame number. 

If using an in-field sky frame, we need to make it in the terminal. First, open a science exposure in QFitsView to determine the ellipse x and y radii that encompass the galaxy. Then also determine the center pixel of the galaxy. Finally, run this command, making sure to cd into the output directory. Note XXX should be the first science frame: 

```bash
cd /Path/to/KSkyWizard/output/directory

cat > kr241226_00XXX.reg <<'EOF'
# Region file format: DS9 version 4.1
image
ellipse(center_x,center_y,radius_x,radius_y,angle)
EOF
```

Note that, if aligned along PA_kin, angle=0. Then, enter in the frame number you created the `.reg` file for in the 'ZAP Mask Frame No.' section (hit enter with cursor in the field), then hit 'Update ZAP mask'. Note that if you did many exposures without dithering, it is valid to use the same ZAP mask for all exposures. Finally, hit 'Process', then type 'q'. This analysis takes a bit and the gui freezes too, so wait until the output updates.

If you are happy with the results, press 'Next-->' and repeat the above sky-subtraction steps for all science frames. Note you can keep ZAP inputs as-is and only update the cubes + do 'Process'.


Now onto stacking the sky-subtracted and CR-corrected science frames with KcwiKit. Close kskywizard and run:
```bash
cd /Users/maxpiper/KcwiKit
conda activate kcwikit
```

We need to create 2 configuration files that live in the directory of our KSkyWizard datafiles. The first is the `.list`, which contains a list of the directory to the cubes we want to stack, followed by how many pixels from the bottom and top of the cube we want to pad (can usually just say 3 3). Run:

```bash
cat > /Users/maxpiper/KCWI_Data/redux/kskywizard/red_kskywizard.list <<'EOF'
/Users/maxpiper/KCWI_Data/redux/kskywizard/kr<night>_00XXX_zap 3 3
/Users/maxpiper/KCWI_Data/redux/kskywizard/kr<night>_00XXX_zap 3 3
/Users/maxpiper/KCWI_Data/redux/kskywizard/kr<night>_00XXX_zap 3 3
EOF
```

The second is the `.par` file which contains the x and y dimensions of the final cube in pixel space (dimension x y) (for large, 67 112; medium, 67 56; small, 134 56) and the pixel scales in arcsec/pix (xpix, ypix) (for large and medium slicer: 0.3; for small slicer: 0.15). Note for dimesions, a good starting point are the prior values which represent the total dimesions of the corresponding IFU slicers - if your target is quite a bit smaller, you can edit those dimensions to be smaller. Additionally, you can set the orientation to be the set sky PA so it maps cleanly onto MaNGA maps. 

We will leave the align_box quantities blank for now.

With the above quantities, run:

```bash
cat > /Users/maxpiper/KCWI_Data/redux/kskywizard/red_kskywizard.par <<'EOF'
dimension x y
align_box x_lower_left y_lower_left x_upper_right y_upper_right
orientation PA
xpix x
ypix y
EOF
```

We will run this in a Jupyter notebook. Run:	
```bash
jupyter notebook
```

Open the `kcwikit_alignment_script.ipynb` file and change the beginning directory to where we are keeping all the data, and change 'fn' to be the name of the `_.list` file just created. First run the 'kcwi.kcwi_align(fn, noalign=True)' command, which will create the `_thum0.fits` file. **It's important to open this file in QFitsView and enter the pixel coordinates here for the alignment box in the .par file we created earlier, as this is the end-product cube and these coordinates will cross-over correctly.** Choose coordinates that incorporate the galaxy center + a padding pixels around this region. Save that file, then run 'kcwi.kcwi_align(fn)'. Inspect the .pngs and ensure that the cross is in the center of all the images. 

Finally, run the final 'kcwi.kcwi_stack(fn, drizzle=0.9, overwrite=True)' stack cell to make your stacked cube! These are named after your `.par` and `.list` names + `[e,i,m,v]cubes.fits`.

---
---
Note that MontagePy command-line tools need to be installed for that final step. If using Apple Silicon machines and this is not the case (as is the issue I ran into), run the following.
```bash
git clone --depth 1 https://github.com/Caltech-IPAC/Montage.git "$HOME/Montage" 
make -C "$HOME/Montage" 
install -m 755 "$HOME/Montage/bin/mProjectCube" "$CONDA_PREFIX/bin/mProjectCube" 
command -v mProjectCube 
file "$CONDA_PREFIX/bin/mProjectCube"
```
This installs the Montage scripts, compiles the tools, and copies `mProjectCube` into your environment's `bin` directory and makes it executable. The final lines check the shell and that it's an Apple Silicon installation, with successful installations giving:
```bash
(kcwikit) maxpiper@Maxs-MacBook-Pro-2 ~ % command -v mProjectCube
/Users/maxpiper/miniforge3-arm64/envs/kcwikit/bin/mProjectCube
(kcwikit) maxpiper@Maxs-MacBook-Pro-2 ~ % file "$CONDA_PREFIX/bin/mProjectCube"
/Users/maxpiper/miniforge3-arm64/envs/kcwikit/bin/mProjectCube: Mach-O 64-bit executable arm64
```
Then, crtl-c out of the current jupyter session, reopen the notebook, and rerun through its contents.



---
---
<h1 align="center"> BLUE ARM REDUCTION </h1>

---
---

In the kcwidrp conda env, cd into where data are stored. Make sure the kcwi.cfg file is in this directory. Run:	
```bash
reduce_kcwi -b -f kb*.fits -g -c kcwi.cfg -st 1
```

We will then make sure the galaxy continuum is not in the sky subtraction. Run:

```bash
cd  /Users/maxpiper/KcwiKit
jupyter notebook
```
Then, open `create_region_masks.ipynb`. Change the directory to it points to your data's `/redux` directory, and ensure the frame roots contain all of the blue frames we want. 

Run the cell, then inspect the output. We want the left plot's ellipse to comfortable encompass the entire galaxy and its faint surrounding region. The right will show the `intf` detector representation with the actual pixels that will be excluded from the sky calculation. Also check the output 'Value IFU area masked' and make sure this is sensible and not ~0% or ~100%. 

If you are happy with the result, run the next cell, which renames those files to the real `_smsk.fits` binary mask files. Then, run the final cell to create the `kcwi.sky` file.

Finally, remove all OBJECT and SKY entries in the `kcwib.proc` file, and delete the `_sky.fits` and `_intk.fits` files from the `/redux` directory for the science frames. Then, cd back to where the data are stored and run:	

```bash
reduce_kcwi -b -f kb*.fits -g -c kcwi.cfg -st 2
```

Remove all the SCIENCE and STANDARD STAR entries from `kcwib.proc` (including their sky's), then we will run stage three of the pipeline. Run:	

```bash
reduce_kcwi -b -f kb*.fits -g -c kcwi.cfg -st 3
```

We will then combine the standard star frames to improve the flux-calibration accuracy. Create a `.list` file with the full path of the `_invsens.fits` files to be combined. Run:

```bash
cat > blue.list <<'EOF'
/Path/to/reduced/kbYYMMDD_XXXXX_invsens.fits
/Path/to/reduced/kbYYMMDD_XXXXX_invsens.fits
/Path/to/reduced/kbYYMMDD_XXXXX_invsens.fits
EOF
```

Then, we will combine them. Run:	

```bash
kcwi_combinestd blue.list
```

This will create a new `blue_invsens.fits` file. Make sure to manually put this into the `/redux` folder. This will also create a bokeh figure comparing the individual curves of the standards. Inspect this - if there are outliers, remove those entries from the `.list` file and rerun the above command. Then, open `kcwib.proc` and remove all of the standard star `_invsens.fits` lines except for one. In this line, replace **both** kbYYMMDD_XXXXX.fits entries with "blue.fits".

Finally, remove all the science frame entries from `kcwib.proc` and rerun the last stage of the pipeline. Run:	

```bash
reduce_kcwi -b -f kb*.fits -g -c kcwi.cfg -st 3
```

For an observing run where blue frames also need KSkyWizard/ZAP, process each chosen blue cube with the KSkyWizard GUI steps described for red above before making the blue stack list. Use the final blue `_zap_icubes.fits` outputs; the current single-exposure blue run instead uses its final DRP `_icubes.fits`.

Now onto stacking the blue science frames with KcwiKit. In the terminal, activate the kcwikit conda env. 

We need to create 2 configuration files that live in the directory of our KSkyWizard datafiles. The first is the `.list`, which contains a list of the directory to the cubes we want to stack, followed by how many pixels from the bottom and top of the cube we want to pad (can usually just say 3 3). Run:

```bash
cat > /Users/maxpiper/KCWI_Data/redux/kskywizard/blue_kskywizard.list <<'EOF'
/Users/maxpiper/KCWI_Data/redux/kb<night>_00XXX 3 3
/Users/maxpiper/KCWI_Data/redux/kb<night>_00XXX 3 3
/Users/maxpiper/KCWI_Data/redux/kb<night>_00XXX 3 3
EOF
```

Use one row per final blue exposure. The present blue reduction uses DRP `_icubes.fits` products, so its roots above omit `_zap`. If a later run takes multiple blue exposures through KSkyWizard/ZAP, put those final products in the list instead, with one `_zap` root per exposure. For example, a list root ending in `kb<night>_00XXX_zap` selects `kb<night>_00XXX_zap_icubes.fits`.

The second is the .par file which contains the x and y dimensions of the final cube in pixel space (dimension x y) (for large, 67 112; medium, 67 56; small, 134 56) and the pixel scales in arcsec/pix (xpix, ypix) (for large and medium slicer: 0.3; for small slicer: 0.15). Note that we will keep the align_box line empty until later. Run:

```bash
cat > /Users/maxpiper/KCWI_Data/redux/kskywizard/blue_kskywizard.par <<'EOF'
dimension x y
align_box x_lower_left y_lower_left x_upper_right y_upper_right
orientation PA
xpix x
ypix y
EOF
```

**IT IS IMPORTANT TO USE THE SAME `.par` ARGUMENTS FOR THE BLUE SIDE AS YOU DID FOR THE RED** The mapping from the blue bins to the red bins relies on both cubes having the same spatial gridding. The easiest way to do this is to open the red `.par` file, copy all the arguments into the above, then run the terminal command to create the blue `.par` file.

We will run this in a Jupyter notebook. Run:	

```bash
conda activate kcwikit
cd /Users/maxpiper/KcwiKit
jupyter notebook
```

Open the `kcwikit_alignment_script.ipynb` file and change the beginning directory to where we are keeping all the data, and change 'fn' to be the name of the `.list` file just created. First run the 'kcwi.kcwi_align(fn, noalign=True)' command, which will create the `_thum0.fits` file. It's important to open this file in QFitsView and enter the pixel coordinates here for the alignment box in the .par file we created earlier, as this is the end-product cube and these coordinates will cross-over correctly. Save that file, then run 'kcwi.kcwi_align(fn)'. Inspect the `_.pngs` and ensure that the cross is in the center of all the images. Then, run the final 'kcwi.kcwi_stack(fn, drizzle=0.9, overwrite=True)' stack line to make your stacked cube!

---

# Fixed science stacks, Gaussian noise, and DAP handoff

We will now perform the final reduction steps. Below we will define terminal variable to save manually typing each function input:

```bash
export KCWI_DATA=/Users/maxpiper/CRD_DAP/data
export DRP_REDUX="$KCWI_DATA/redux"
export KSKYWIZARD_OUT="$DRP_REDUX/kskywizard"
export NOISE_ROOT="$KCWI_DATA/noise_calibration"
mkdir -p "$NOISE_ROOT"
```

With these, we can first perform gaussian nosie realizations needed for the DAP, then perform the final validation steps of the reduced data to ensure the stack is good and the needed emission lines are present. Finally, we'll create the master DRP products needed from the DRP-DAP handoff.

## 1. Generate the stack recipes from the two lists

`make_recipe.py` reads every non-comment row, resolves its final FITS cube, checks the matching `.par` and `.shift.list`, and writes a recipe with the exact exposure count, order, trims, and fixed drizzle settings. It stops on missing files or mismatched shift rows. The names are symmetric for blue and red; whether a particular exposure was ZAP-processed is encoded in that exposure's list root. Run after both lists and alignments are final:

```bash
python /Users/maxpiper/CRD_DRP/noise/make_recipe.py \
  --list "$KSKYWIZARD_OUT/red_kskywizard.list" --arm RH3 \
  --output "$NOISE_ROOT/red_recipe.json"

python /Users/maxpiper/CRD_DRP/noise/make_recipe.py \
  --list "$KSKYWIZARD_OUT/blue_kskywizard.list" --arm BL \
  --output "$NOISE_ROOT/blue_recipe.json"
```

If your manual stack used settings other than drizzle 0.9, sigma clip 10, or `npix_trim=3`, pass the actual `--drizzle`, `--nsigma-clip`, and `--npix-trim` values to **both** recipe commands. The tool will not overwrite an existing recipe; use a new reduction directory for a new run.

We will now audit the inputs without creating a stack. run:

```bash
python /Users/maxpiper/CRD_DRP/noise/stack_noise.py \
  --recipe "$NOISE_ROOT/red_recipe.json" --output-dir "$NOISE_ROOT/red_science" \
  --science-only --audit-only

python /Users/maxpiper/CRD_DRP/noise/stack_noise.py \
  --recipe "$NOISE_ROOT/blue_recipe.json" --output-dir "$NOISE_ROOT/blue_science" \
  --science-only --audit-only
```

## 2. Make and inspect the science stacks

Run:

```bash
python /Users/maxpiper/CRD_DRP/noise/stack_noise.py \
  --recipe "$NOISE_ROOT/red_recipe.json" --output-dir "$NOISE_ROOT/red_science" --science-only

python /Users/maxpiper/CRD_DRP/noise/stack_noise.py \
  --recipe "$NOISE_ROOT/blue_recipe.json" --output-dir "$NOISE_ROOT/blue_science" --science-only
```

Each directory contains `science_stack/stack_{i,v,m,e}cubes.fits` and a `recipe_for_noise.json` tied to that **new** science stack. Do not move the science stack after this point: the noise recipe stores its absolute path.

For visual QA, open each `stack_[e,i,m,v]cubes.fits` in QFitsView. Confirm the galaxy is centered, the spatial footprint agrees with the alignment plots, the exposure time declines only where expected near edges, that the variance is finite and nonnegative wherever exposure is positive, and that masks do not unexpectedly remove the galaxy. The earlier alignment notebook makes alignment plots, and validation 01 below makes minimum-flux and corruption maps.

Next, run the stack-integrity check before spending time on noise realizations. First cd into the CRD_DRP directory, then run the 01 validation script:

```bash
cd /Users/maxpiper/CRD_DRP
python validation/01_validate_kcwikit_stacks.py \
  --blue-icube "$NOISE_ROOT/blue_science/science_stack/stack_icubes.fits" \
  --red-icube "$NOISE_ROOT/red_science/science_stack/stack_icubes.fits" \
  --output-dir validation_products/01_stack_integrity
```

Inspect the created PNG maps. Look for any `FAIL` flags; some narrow sky residuals can trigger the conservative pre-mask scan. Check the candidate wavelengths against the atmospheric mask and review their spatial/spectral behavior before deciding whether the stack is scientifically usable. A `WARN` flag also needs review of the listed spectral features.

## 3. Generate Gaussian noise-stack realizations

Each draw replaces exposure flux with independent zero-mean Gaussian samples from `UNCERT`, retaining the other FITS extensions. The saved shifts and stack configuration are replayed. The tool first reproduces the science stack, then checks that each draw leaves variance, mask, and exposure products unchanged. Run red and blue as separate commands:

```bash
python /Users/maxpiper/CRD_DRP/noise/stack_noise.py \
  --recipe "$NOISE_ROOT/red_science/recipe_for_noise.json" \
  --output-dir "$NOISE_ROOT/red_noise" --realizations 32 --seed 20261021 --workers 10

python /Users/maxpiper/CRD_DRP/noise/stack_noise.py \
  --recipe "$NOISE_ROOT/blue_science/recipe_for_noise.json" \
  --output-dir "$NOISE_ROOT/blue_noise" --realizations 32 --seed 20261022 --workers 10
```

`--workers` runs independent realizations in isolated processes. Start with 2: more workers need more RAM and temporary disk, and may not scale linearly `--workers 1` is the low-memory behavior. Before a 32-draw run, check free space; each retained mock flux cube is roughly the size of its science flux cube. Four realizations (`--realizations 4`) are a quick workflow test and meet Script 2's minimum, but 32 give a less noisy estimate of the per-bin variance. They are a practical target, not a scientifically established magic number. With only four Gaussian draws, the median sample variance used by Script 2 can bias the resulting scale low (about 11% in an idealized constant-variance case); at 32 draws the analogous bias is about 1%. Check scale stability across seeds/counts when interpreting results. A completed `noise_manifest.json` records the exact inputs and output hashes. If a stack fails, inspect the incomplete output and rerun into a new directory.

## 4. Make atmospheric masks and validate the reduction package

Now, we will make the atmospheric masks. For the reference cubes, use the science stacks and not the mock flux stacks.

```bash
cd /Users/maxpiper/CRD_DRP
python validation/02_build_atmospheric_masks.py \
  --blue-icube "$NOISE_ROOT/blue_science/science_stack/stack_icubes.fits" \
  --red-icube "$NOISE_ROOT/red_science/science_stack/stack_icubes.fits" \
  --blue-reference-cube "$DRP_REDUX/kb241226_00118_icubes.fits" \
  --blue-reference-cube "$DRP_REDUX/kb241226_00119_icubes.fits" \
  --red-reference-cube "$DRP_REDUX/kr241226_00172_icubed.fits" \
  --red-reference-cube "$DRP_REDUX/kr241226_00173_icubed.fits" \
  --red-reference-cube "$DRP_REDUX/kr241226_00174_icubed.fits" \
  --red-reference-cube "$DRP_REDUX/kr241226_00175_icubed.fits" \
  --red-telluric-spectrum "$DRP_REDUX/kr241226_00110_standard_spec1d_tellmodel.fits" \
  --red-telluric-medium air \
  --known-line-list data/known_sky_lines.ecsv \
  --output-dir validation_products/02_atmospheric_masks
```

Finally, we will validate the reduction package using the prior validation products. Run:
```bash
python validation/03_validate_reduction_package.py \
  --blue-icube "$NOISE_ROOT/blue_science/science_stack/stack_icubes.fits" \
  --red-icube "$NOISE_ROOT/red_science/science_stack/stack_icubes.fits" \
  --blue-atmospheric-mask validation_products/02_atmospheric_masks/blue_atmospheric_mask.fits \
  --blue-atmospheric-intervals validation_products/02_atmospheric_masks/blue_atmospheric_mask.ecsv \
  --red-atmospheric-mask validation_products/02_atmospheric_masks/red_atmospheric_mask.fits \
  --red-atmospheric-intervals validation_products/02_atmospheric_masks/red_atmospheric_mask.ecsv \
  --atmospheric-mask-summary validation_products/02_atmospheric_masks/atmospheric_mask_summary.json \
  --output-dir validation_products/03_reduction_package
```

Inspect `reduction_package_validation.json`, as this post-mask check tests whether extreme negative features remain outside the atmospheric mask; it does not replace your review of the separate pre-mask integrity summary. The primary DRP -> DAP handoff file is `CRD_DRP_reduction_manifest.json`, which lists which reduced files are needed and where they live. Do your best not to move these reduced files after they are created. If absolutely needed, make sure to change their directory locations in this file. 

## 5. Final DRP -> DAP Handoff Notes

In `.../CRD_DAP/config/<target>.py`, set the four `BL_*CUBE` paths to `.../blue_science/science_stack/stack_{i,v,m,e}cubes.fits`, the four `RH3_*CUBE` paths to the red equivalents, and the two `*_NOISE_STACK_MANIFEST` paths to `.../blue_noise/noise_manifest.json` and `.../red_noise/noise_manifest.json`. Update the target's master arcs and ancillary inputs with the corresponding `kcwidrp` products. Use the new reduction-package manifest in Script 1 and then run Scripts 2 and 3 with new run names. For the specific CRD_DAP pipeline calls, see `.../CRD_DAP/PIPELINE_CALLS.md`.

Congratulations! You have just finished all the remaining steps in the CRD_DRP. If you have any feedback on these instructions or if any issues arise that you cannot figure out yourself, feel free to post on the GitHub Issues tab, or email me directly at `mpiper@keck.hawaii.edu`, and I will try my best to help with your issue. Happy data analysis!