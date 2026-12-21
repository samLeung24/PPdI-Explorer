from pymol import cmd,stored

set depth_cue, 1
set fog_start, 0.4

set_color b_col, [36,36,85]
set_color t_col, [10,10,10]
set bg_rgb_bottom, b_col
set bg_rgb_top, t_col      
set bg_gradient

set  spec_power  =  200
set  spec_refl   =  0

load "data/2BZ0.pdb", protein
create ligands, protein and organic
select xlig, protein and organic
delete xlig

hide everything, all

color white, elem c
color bluewhite, protein
#show_as cartoon, protein
show surface, protein
#set transparency, 0.15

show sticks, ligands
set stick_color, magenta




# SAS points

load "data/2BZ0.pdb_points.pdb.gz", points
hide nonbonded, points
show nb_spheres, points
set sphere_scale, 0.2, points
cmd.spectrum("b", "green_red", selection="points", minimum=0, maximum=0.7)


stored.list=[]
cmd.iterate("(resn STP)","stored.list.append(resi)")    # read info about residues STP
lastSTP=stored.list[-1] # get the index of the last residue
hide lines, resn STP

cmd.select("rest", "resn STP and resi 0")

for my_index in range(1,int(lastSTP)+1): cmd.select("pocket"+str(my_index), "resn STP and resi "+str(my_index))
for my_index in range(1,int(lastSTP)+1): cmd.show("spheres","pocket"+str(my_index))
for my_index in range(1,int(lastSTP)+1): cmd.set("sphere_scale","0.4","pocket"+str(my_index))
for my_index in range(1,int(lastSTP)+1): cmd.set("sphere_transparency","0.1","pocket"+str(my_index))



set_color pcol1 = [0.361,0.576,0.902]
select surf_pocket1, protein and id [2023,2024,2025,2030,2283,2301,2031,2032,1723,1724,1820,1713,2033,2146,2193,2194,1793,1805,2121,2123,2145,1700,1695,1704,1707,1708,1709,2086,2021,2022,2085,2112,2051,1843,1844,2508,2468,2482,2485,1813,1684,2507,2509,2510,2467] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.490,0.278,0.702]
select surf_pocket2, protein and id [394,512,535,536,1160,1162,1120,1134,396,400,401,953,416,405,415,399,382,387,376,392,1110,778,717,722,723,724,725,935,811,815,485,497,813,714,715,716,743,775,777,804,885,886,838] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.902,0.361,0.682]
select surf_pocket3, protein and id [244,690,240,241,242,688,243,226,233,2070,193,2068,2078,1716,2060,1717,1995,2012,2016,2017,2053,2056,2064,2047,2079,1718,410,691,692,1999,2000,1996,1998,1550,1551,1552,1541,1543,408,409,708,711,704,687,235,1534,1549,760,762,746,748,752,756,764,739,745,771] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.702,0.408,0.278]
select surf_pocket4, protein and id [524,525,526,527,552,471,1747,435,439,457,458,463,465,467,459,460,1766,1767,1768,1771,1773,1774,553,1775,1743,1822,544,516,514,515,1824,1860,1861,1823,1825,1831,1833,1832,1834,1835] 
set surface_color,  pcol4, surf_pocket4 
   

deselect

orient
