# visualize_dsasa_apo.pml
# APO (unbound) BTK kinase — mirror views of visualize_dsasa_epitopes.pml
# Open side-by-side with the bound-state script for comparison.
#
# Loads ONLY 1K2P (apo), colours the SAME dSASA residues so you can see
# how they look in the unbound conformation.
#
# Run:  pymol btk/visualize_dsasa_apo.pml
# Date: 2026-03-26

# -----------------------------------------------------------------------
# Global render settings (match bound-state script exactly)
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
# Same colour palette as bound-state script
# -----------------------------------------------------------------------
set_color dsasa_high,    [0.85, 0.12, 0.10]
set_color dsasa_mid,     [0.93, 0.52, 0.13]
set_color dsasa_buried,  [0.16, 0.38, 0.78]
set_color neutral_grey,  [0.70, 0.72, 0.76]
set_color apo_base,      [0.82, 0.80, 0.76]
set_color ligand_cyan,   [0.18, 0.78, 0.82]

# -----------------------------------------------------------------------
# Load both structures — we need the bound one ONLY for alignment,
# then we hide it so the window shows apo alone.
# -----------------------------------------------------------------------
load btk/structures/8fd9_btk_acalabrutinib.cif, btk_bound
load btk/extra_structures/1k2p_btk_apo.cif,     btk_apo

remove solvent
hide everything

# Align apo onto bound so the orientation matches the other window
align btk_apo and chain A, btk_bound and chain A

# -----------------------------------------------------------------------
# Named selections on the APO structure (same residue numbers)
# -----------------------------------------------------------------------
select apo_prot,         btk_apo and chain A and polymer.protein

# dSASA > 50 — these are LESS exposed in apo (will look buried here)
select dsasa_high_apo,   btk_apo and chain A and resi 645+466+491+398+425+488+516+573+551+400

# dSASA 20-50
select dsasa_mid_apo,    btk_apo and chain A and resi 572+408+544+574+485+620+484+439+418+434

# dSASA < -50 — these are MORE exposed in apo (will look exposed here)
select dsasa_buried_apo, btk_apo and chain A and resi 654+489+397+554+412+437+547

# Epitope patch 1 – C-lobe (540-580)
select patch1_apo,  btk_apo and chain A and resi 551+573+572+574+544+555

# Epitope patch 2 – hinge / activation loop (466-491)
select patch2_apo,  btk_apo and chain A and resi 466+491+488+485+484+469

# mBER hotspot top-10
select mber_top10_apo, btk_apo and chain A and resi 645+466+491+398+425+488+516+573+551+400

# Ghost of acalabrutinib position (from bound structure, kept as spatial ref)
select acala_ghost, btk_bound and resn XQQ


# ================================================================
# SCENE 1: dsasa_overview  (apo alone, same orientation as bound)
# ================================================================
disable all
enable btk_apo

hide labels, all
show cartoon, apo_prot
color apo_base, apo_prot
set cartoon_transparency, 0.0, apo_prot

# Show ghost ligand position so you can see where acalabrutinib WOULD sit
enable btk_bound
show sticks, acala_ghost
color ligand_cyan, acala_ghost
set stick_transparency, 0.65, acala_ghost
hide cartoon, btk_bound
hide everything, btk_bound and not acala_ghost

# Colour dSASA residues on APO — same colours as bound window
# Red residues = will look BURIED here (they open up only when drug binds)
color dsasa_high,   dsasa_high_apo
color dsasa_mid,    dsasa_mid_apo
color dsasa_buried, dsasa_buried_apo

show sticks, dsasa_high_apo or dsasa_mid_apo or dsasa_buried_apo

set label_size, 11
label dsasa_high_apo   and name CA, "%s%s" % (resn, resi)
label dsasa_mid_apo    and name CA, "%s%s" % (resn, resi)
label dsasa_buried_apo and name CA, "%s%s" % (resn, resi)

orient apo_prot
zoom  apo_prot, 5
scene dsasa_overview, store


# ================================================================
# SCENE 2: epitope_patch_1  (C-lobe close-up, apo)
# ================================================================
disable all
enable btk_apo

hide labels, all
show cartoon, apo_prot
color apo_base, apo_prot
set cartoon_transparency, 0.0, apo_prot

show surface, apo_prot
set surface_color, white
set transparency, 0.72

# Ghost ligand
enable btk_bound
show sticks, acala_ghost
color ligand_cyan, acala_ghost
set stick_transparency, 0.65, acala_ghost
hide cartoon, btk_bound
hide everything, btk_bound and not acala_ghost

# Patch 1 residues
show sticks, patch1_apo
color dsasa_high, btk_apo and chain A and resi 551+573
color dsasa_mid,  btk_apo and chain A and resi 572+574+544+555

set label_size, 14
label patch1_apo and name CA, "%s%s" % (resn, resi)

orient patch1_apo or acala_ghost
zoom  patch1_apo or acala_ghost, 8
scene epitope_patch_1, store


# ================================================================
# SCENE 3: epitope_patch_2  (hinge / activation loop, apo)
# ================================================================
disable all
enable btk_apo

hide labels, all
show cartoon, apo_prot
color apo_base, apo_prot
set cartoon_transparency, 0.0, apo_prot

show surface, apo_prot
set surface_color, white
set transparency, 0.72

# Ghost ligand
enable btk_bound
show sticks, acala_ghost
color ligand_cyan, acala_ghost
set stick_transparency, 0.65, acala_ghost
hide cartoon, btk_bound
hide everything, btk_bound and not acala_ghost

# Patch 2 residues
show sticks, patch2_apo
color dsasa_high, btk_apo and chain A and resi 466+491+488
color dsasa_mid,  btk_apo and chain A and resi 485+484+469

set label_size, 14
label patch2_apo and name CA, "%s%s" % (resn, resi)

orient patch2_apo or acala_ghost
zoom  patch2_apo or acala_ghost, 8
scene epitope_patch_2, store


# ================================================================
# SCENE 4: mber_targets  (top-10 hotspots as spheres, apo)
# ================================================================
disable all
enable btk_apo

hide labels, all
show cartoon, apo_prot
color apo_base, apo_prot
set cartoon_transparency, 0.0, apo_prot

# Ghost ligand
enable btk_bound
show sticks, acala_ghost
color ligand_cyan, acala_ghost
set stick_transparency, 0.65, acala_ghost
hide cartoon, btk_bound
hide everything, btk_bound and not acala_ghost

# Spheres — same gradient colours as bound window
show spheres, mber_top10_apo and name CA
set sphere_scale, 0.80, mber_top10_apo and name CA

set_color mber_r1,  [0.90, 0.05, 0.05]
set_color mber_r2,  [0.88, 0.14, 0.08]
set_color mber_r3,  [0.86, 0.22, 0.10]
set_color mber_r4,  [0.85, 0.30, 0.12]
set_color mber_r5,  [0.83, 0.38, 0.14]
set_color mber_r6,  [0.86, 0.46, 0.14]
set_color mber_r7,  [0.88, 0.54, 0.14]
set_color mber_r8,  [0.90, 0.62, 0.15]
set_color mber_r9,  [0.92, 0.68, 0.16]
set_color mber_r10, [0.93, 0.74, 0.18]

color mber_r1,  btk_apo and chain A and resi 645 and name CA
color mber_r2,  btk_apo and chain A and resi 466 and name CA
color mber_r3,  btk_apo and chain A and resi 491 and name CA
color mber_r4,  btk_apo and chain A and resi 398 and name CA
color mber_r5,  btk_apo and chain A and resi 425 and name CA
color mber_r6,  btk_apo and chain A and resi 488 and name CA
color mber_r7,  btk_apo and chain A and resi 516 and name CA
color mber_r8,  btk_apo and chain A and resi 573 and name CA
color mber_r9,  btk_apo and chain A and resi 551 and name CA
color mber_r10, btk_apo and chain A and resi 400 and name CA

color mber_r1,  btk_apo and chain A and resi 645
color mber_r2,  btk_apo and chain A and resi 466
color mber_r3,  btk_apo and chain A and resi 491
color mber_r4,  btk_apo and chain A and resi 398
color mber_r5,  btk_apo and chain A and resi 425
color mber_r6,  btk_apo and chain A and resi 488
color mber_r7,  btk_apo and chain A and resi 516
color mber_r8,  btk_apo and chain A and resi 573
color mber_r9,  btk_apo and chain A and resi 551
color mber_r10, btk_apo and chain A and resi 400

set label_size, 13
set label_color, gray30
label mber_top10_apo and name CA, "%s%s" % (resn, resi)

orient mber_top10_apo
zoom  mber_top10_apo, 8
scene mber_targets, store


# -----------------------------------------------------------------------
# Return to scene 1 on open
# -----------------------------------------------------------------------
disable all
enable btk_apo
enable btk_bound
hide everything, btk_bound and not acala_ghost
scene dsasa_overview, recall
