# BTK domain context + ATP transfer mechanism
# Run from repo root:
#   pymol btk/visualize_btk_context_and_mechanism.pml
#
# Note:
# - The domain-context scene uses experimental BTK core structure 8GMB.
# - The ATP-transfer scene uses wild-type BTK kinase domain 1K2P.
# - ATP analog and substrate peptide are transferred by structural alignment
#   from insulin receptor kinase 1IR3 because an experimental ATP-bound BTK
#   structure was not available in the structures selected here.

reinitialize
bg_color white
set ray_opaque_background, off
set antialias, 2
set specular, 0.15
set depth_cue, 0
set stick_radius, 0.22
set cartoon_fancy_helices, 1
set label_font_id, 7
set label_size, 18
set label_color, black
set dash_gap, 0.25
set dash_length, 0.2
set dash_radius, 0.08

set_color sh3_rose, [0.84, 0.49, 0.56]
set_color sh2_teal, [0.14, 0.53, 0.57]
set_color kinase_gold, [0.86, 0.66, 0.22]
set_color linker_grey, [0.74, 0.74, 0.74]
set_color nucleotide_orange, [0.92, 0.51, 0.16]
set_color substrate_cyan, [0.15, 0.68, 0.74]
set_color catalytic_red, [0.82, 0.22, 0.20]
set_color catalytic_blue, [0.19, 0.42, 0.78]
set_color catalytic_green, [0.20, 0.62, 0.34]
set_color mg_purple, [0.56, 0.34, 0.76]

load btk/extra_structures/8gmb_btk_full_length_partial.cif, btk_core
load btk/extra_structures/1k2p_btk_apo.cif, btk_apo
load btk/extra_structures/1ir3_irk_atp_substrate.cif, irk_template

remove solvent
hide everything

# Transfer the ATP analog + substrate geometry onto BTK by kinase-domain alignment.
super irk_template and chain A and polymer.protein and name CA, btk_apo and chain A and polymer.protein and name CA

# Domain context selections on 8GMB.
select core_visible, btk_core and chain A and polymer.protein
select sh3_domain, btk_core and chain A and resi 214-275
select sh2_domain, btk_core and chain A and resi 276-379
select kinase_domain, btk_core and chain A and resi 395-659
select sh2_kinase_gap, btk_core and chain A and resi 380-394

# Mechanism selections on 1K2P + aligned 1IR3 ligand/template.
select btk_kinase, btk_apo and chain A and polymer.protein
select atp_template, irk_template and resn ANP
select mg_template, irk_template and resn MG
select substrate_peptide, irk_template and chain B and polymer.protein
select substrate_acceptor, irk_template and chain B and resi 10
select catalytic_residues, btk_apo and chain A and resi 430+445+521+526+539+551
select catalytic_lys, btk_apo and chain A and resi 430
select catalytic_glu, btk_apo and chain A and resi 445
select catalytic_hrd, btk_apo and chain A and resi 521+526
select catalytic_dfg, btk_apo and chain A and resi 539
select activation_loop, btk_apo and chain A and resi 551

# -------------------------------
# Scene 1: BTK domain context
# -------------------------------
disable all
enable btk_core

hide labels, all
show cartoon, core_visible
set cartoon_transparency, 0.0, core_visible

color linker_grey, core_visible
color sh3_rose, sh3_domain
color sh2_teal, sh2_domain
color kinase_gold, kinase_domain
show sticks, sh2_domain and name CA+C+N+O
show sticks, kinase_domain and resi 430+445+521+539+551
color catalytic_red, kinase_domain and resi 430+521+539
color catalytic_blue, kinase_domain and resi 445+551

label btk_core and chain A and resi 250 and name CA, "SH3 core"
label btk_core and chain A and resi 307 and name CA, "SH2 domain 276-379"
label btk_core and chain A and resi 430 and name CA, "kinase domain 395-659"
label btk_core and chain A and resi 386 and name CA, "linker / gap"

orient core_visible
zoom core_visible, 14
scene domain_context, store

# -------------------------------
# Scene 2: ATP transfer mechanism
# -------------------------------
disable all
enable btk_apo
enable irk_template

hide labels, all
hide cartoon, irk_template
hide sticks, irk_template
hide lines, irk_template
hide everything, substrate_peptide
hide everything, atp_template
hide everything, mg_template

show cartoon, btk_kinase
set cartoon_transparency, 0.0, btk_kinase
color linker_grey, btk_kinase

show sticks, atp_template
color nucleotide_orange, atp_template
show spheres, mg_template
set sphere_scale, 0.32, mg_template
color mg_purple, mg_template

show sticks, substrate_peptide
color substrate_cyan, substrate_peptide

show sticks, catalytic_residues
color catalytic_red, catalytic_lys
color catalytic_blue, catalytic_glu
color catalytic_green, catalytic_hrd
color catalytic_red, catalytic_dfg
color hotpink, activation_loop

distance gamma_transfer, irk_template and resn ANP and name PG, irk_template and chain B and resi 10 and name OH
distance mg1_contact, irk_template and resn MG and id 301, irk_template and resn ANP and name O1B
distance mg2_contact, irk_template and resn MG and id 302, irk_template and resn ANP and name O2G

label btk_apo and chain A and resi 430 and name CA, "Lys430"
label btk_apo and chain A and resi 445 and name CA, "Glu445"
label btk_apo and chain A and resi 521 and name CA, "Asp521 HRD"
label btk_apo and chain A and resi 526 and name CA, "Asn526"
label btk_apo and chain A and resi 539 and name CA, "Asp539 DFG"
label btk_apo and chain A and resi 551 and name CA, "Tyr551"
label irk_template and chain B and resi 10 and name OH, "substrate Tyr-OH"

pseudoatom mechanism_note, irk_template and resn ANP
label mechanism_note, "ATP analog placed by aligned kinase template"
pseudoatom transfer_note, irk_template and chain B and resi 10 and name OH
label transfer_note, "gamma-phosphate transfer to substrate Tyr"

orient btk_kinase or atp_template or substrate_peptide
zoom btk_kinase or atp_template or substrate_peptide, 9
scene atp_transfer_mechanism, store

disable all
enable btk_core
scene domain_context, recall
