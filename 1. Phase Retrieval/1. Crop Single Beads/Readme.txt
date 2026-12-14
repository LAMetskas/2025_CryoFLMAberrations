Step 1: crop a single bead and a background region
===================================================

Crop_single_beads_1p.m   Crops a 64 x 64 sub-region around a single bead from
                         the z-stack and saves subregion_ch1_s.mat.
Crop_single_noise_1p.m   Crops a 64 x 64 bead-free region of the same z-stack
                         and saves subregion_ch1_n.mat.

Requirements: MATLAB, DIPimage 2.9 (set dipimage_dir at the top of each
script) and pickbead.m (in 2. Phase Retrieval/Support/Github/helpers).

Usage
1. Set dataset = 'RT' or 'Cryo' at the top of both scripts.
2. Run Crop_single_beads_1p.m and select an isolated bead.
3. Run Crop_single_noise_1p.m and select a region without beads.
4. Both files are saved in the dataset folder of 3. Test Data, as
   subregion_ch1_s.mat (variables subregion_ch1_s, ims_Ztrue_plane1_s) and
   subregion_ch1_n.mat (variables subregion_ch1_n, ims_Ztrue_plane1_n).
5. Continue with main.m in 2. Phase Retrieval, using the same dataset.
