# visualize_dsasa_epitopes.pml
# dSASA-guided epitope visualization for BTK kinase domain
#
# Structures:
#   btk_bound : 8FD9  BTK kinase + acalabrutinib (XQQ)  chain A
#   btk_apo   : 1K2P  BTK kinase apo                    chain A
#
# dSASA = SASA(apo) - SASA(bound).  Positive values = residues more exposed
# in the drug-bound state (conformational epitopes / allosteric opening).
# Negative values = residues buried by the drug.
#
# Run from repo root:
#   pymol btk/visualize_dsasa_epitopes.pml
#
# Date: 2026-03-26

# -----------------------------------------------------------------------
# Global render settings  (match workspace conventions in visualize_btk_structures.pml)
# -----------------------------------------------------------------------
reinitialize
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set specular, 0.15
set depth_cue, 0
set stick_radius, 0.20
set sphere_scale, 0.55
set cartoon_fancy_helices, 1
set label_font_id, 7
set label_size, 14
set label_color, gray40
set label_position, [1.5, 1.5, 0]

# -----------------------------------------------------------------------
# Custom colour palette
# -----------------------------------------------------------------------
set_color dsasa_high,    [0.85, 0.12, 0.10]   # deep red  – dSASA > 50
set_color dsasa_mid,     [0.93, 0.52, 0.13]   # orange    – dSASA 20-50
set_color dsasa_buried,  [0.16, 0.38, 0.78]   # blue      – dSASA < -50
set_color neutral_grey,  [0.70, 0.72, 0.76]   # btk_bound cartoon base
set_color apo_wheat,     [0.90, 0.82, 0.65]   # btk_apo cartoon
set_color ligand_cyan,   [0.18, 0.78, 0.82]   # acalabrutinib

# -----------------------------------------------------------------------
# Load structures
# -----------------------------------------------------------------------
load btk/structures/8fd9_btk_acalabrutinib.cif, btk_bound
load btk/extra_structures/1k2p_btk_apo.cif,     btk_apo

remove solvent
hide everything

# -----------------------------------------------------------------------
# Align apo onto bound (chain A CA atoms for clean superposition)
# -----------------------------------------------------------------------
align btk_apo and chain A, btk_bound and chain A

# -----------------------------------------------------------------------
# Named selections – protein chains and ligand
# -----------------------------------------------------------------------
select bound_prot,   btk_bound and chain A and polymer.protein
select apo_prot,     btk_apo   and chain A and polymer.protein
select acala_lig,    btk_bound and resn XQQ

# dSASA > 50  (high positive: conformationally exposed in bound state)
select dsasa_high_sel,   btk_bound and chain A and resi 645+466+491+398+425+488+516+573+551+400

# dSASA 20-50  (moderate positive)
select dsasa_mid_sel,    btk_bound and chain A and resi 572+408+544+574+485+620+484+439+418+434

# dSASA < -50  (buried by drug)
select dsasa_buried_sel, btk_bound and chain A and resi 654+489+397+554+412+437+547

# Epitope patch 1 – C-lobe cluster (residues 540-580 region)
select patch1_res,  btk_bound and chain A and resi 551+573+572+574+544+555

# Epitope patch 2 – hinge / activation loop (residues 466-491 region)
select patch2_res,  btk_bound and chain A and resi 466+491+488+485+484+469

# mBER hotspot top-10
select mber_top10,  btk_bound and chain A and resi 645+466+491+398+425+488+516+573+551+400


# ================================================================
# SCENE 1: dsasa_overview
# Both structures overlaid. dSASA residues coloured by magnitude.
# ================================================================
disable all
enable btk_bound
enable btk_apo

hide labels, all
show cartoon, bound_prot
show cartoon, apo_prot

# Base colours
color neutral_grey, bound_prot
color apo_wheat,    apo_prot
set cartoon_transparency, 0.0,  bound_prot
set cartoon_transparency, 0.40, apo_prot

# Acalabrutinib
show sticks, acala_lig
color ligand_cyan, acala_lig

# Overlay dSASA colour coding on btk_bound cartoon
color dsasa_high,   dsasa_high_sel
color dsasa_mid,    dsasa_mid_sel
color dsasa_buried, dsasa_buried_sel

# Show key residues as sticks so they are distinguishable
show sticks, dsasa_high_sel or dsasa_mid_sel or dsasa_buried_sel

# Subtle CA labels for the dSASA residue sets
set label_size, 11
label dsasa_high_sel   and name CA, "%s%s" % (resn, resi)
label dsasa_mid_sel    and name CA, "%s%s" % (resn, resi)
label dsasa_buried_sel and name CA, "%s%s" % (resn, resi)

orient bound_prot
zoom  bound_prot, 5
scene dsasa_overview, store


# ================================================================
# SCENE 2: epitope_patch_1
# C-lobe cluster close-up (residues 540-580 region)
# ================================================================
disable all
enable btk_bound

hide labels, all
show cartoon, bound_prot
color neutral_grey, bound_prot
set cartoon_transparency, 0.0, bound_prot

# Semi-transparent surface for context
show surface, bound_prot
set surface_color, white
set transparency, 0.72

# Acalabrutinib
show sticks, acala_lig
color ligand_cyan, acala_lig

# Patch 1 residues
show sticks, patch1_res
color dsasa_high,  btk_bound and chain A and resi 551+573
color dsasa_mid,   btk_bound and chain A and resi 572+574+544+555

set label_size, 14
label patch1_res and name CA, "%s%s" % (resn, resi)

orient patch1_res or acala_lig
zoom  patch1_res or acala_lig, 8
scene epitope_patch_1, store


# ================================================================
# SCENE 3: epitope_patch_2
# Hinge / activation loop close-up (residues 466-491 region)
# ================================================================
disable all
enable btk_bound

hide labels, all
show cartoon, bound_prot
color neutral_grey, bound_prot
set cartoon_transparency, 0.0, bound_prot

show surface, bound_prot
set surface_color, white
set transparency, 0.72

show sticks, acala_lig
color ligand_cyan, acala_lig

# Patch 2 residues
show sticks, patch2_res
color dsasa_high, btk_bound and chain A and resi 466+491+488
color dsasa_mid,  btk_bound and chain A and resi 485+484+469

set label_size, 14
label patch2_res and name CA, "%s%s" % (resn, resi)

orient patch2_res or acala_lig
zoom  patch2_res or acala_lig, 8
scene epitope_patch_2, store


# ================================================================
# SCENE 4: mber_targets
# Top-10 hotspot residues shown as spheres, gradient red by dSASA rank.
# Rank order (highest dSASA → lowest): 645, 466, 491, 398, 425,
#                                      488, 516, 573, 551, 400
# ================================================================
disable all
enable btk_bound

hide labels, all
show cartoon, bound_prot
color neutral_grey, bound_prot
set cartoon_transparency, 0.0, bound_prot

# Acalabrutinib as reference context
show sticks, acala_lig
color ligand_cyan, acala_lig

# Spheres for each hotspot – colour gradient from bright red (rank 1)
# to lighter red/orange (rank 10).  Each residue is addressed individually
# so the gradient is explicit and reproducible.
show spheres, mber_top10 and name CA
set sphere_scale, 0.80, mber_top10 and name CA

# Rank 1 – brightest red
set_color mber_r1,  [0.90, 0.05, 0.05]
# Rank 2-3
set_color mber_r2,  [0.88, 0.14, 0.08]
set_color mber_r3,  [0.86, 0.22, 0.10]
# Rank 4-5
set_color mber_r4,  [0.85, 0.30, 0.12]
set_color mber_r5,  [0.83, 0.38, 0.14]
# Rank 6-7
set_color mber_r6,  [0.86, 0.46, 0.14]
set_color mber_r7,  [0.88, 0.54, 0.14]
# Rank 8-10 – warm orange-red
set_color mber_r8,  [0.90, 0.62, 0.15]
set_color mber_r9,  [0.92, 0.68, 0.16]
set_color mber_r10, [0.93, 0.74, 0.18]

color mber_r1,  btk_bound and chain A and resi 645 and name CA
color mber_r2,  btk_bound and chain A and resi 466 and name CA
color mber_r3,  btk_bound and chain A and resi 491 and name CA
color mber_r4,  btk_bound and chain A and resi 398 and name CA
color mber_r5,  btk_bound and chain A and resi 425 and name CA
color mber_r6,  btk_bound and chain A and resi 488 and name CA
color mber_r7,  btk_bound and chain A and resi 516 and name CA
color mber_r8,  btk_bound and chain A and resi 573 and name CA
color mber_r9,  btk_bound and chain A and resi 551 and name CA
color mber_r10, btk_bound and chain A and resi 400 and name CA

# Cartoon colour for hotspot residues – use the same gradient
color mber_r1,  btk_bound and chain A and resi 645
color mber_r2,  btk_bound and chain A and resi 466
color mber_r3,  btk_bound and chain A and resi 491
color mber_r4,  btk_bound and chain A and resi 398
color mber_r5,  btk_bound and chain A and resi 425
color mber_r6,  btk_bound and chain A and resi 488
color mber_r7,  btk_bound and chain A and resi 516
color mber_r8,  btk_bound and chain A and resi 573
color mber_r9,  btk_bound and chain A and resi 551
color mber_r10, btk_bound and chain A and resi 400

# Labels on CA atoms – residue name + number
set label_size, 13
set label_color, gray30
label mber_top10 and name CA, "%s%s" % (resn, resi)

orient mber_top10
zoom  mber_top10, 8
scene mber_targets, store


# -----------------------------------------------------------------------
# Return to scene 1 on open
# -----------------------------------------------------------------------
disable all
enable btk_bound
enable btk_apo
scene dsasa_overview, recall
