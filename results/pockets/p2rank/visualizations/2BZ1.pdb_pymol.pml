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

load "data/2BZ1.pdb", protein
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

load "data/2BZ1.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [423,1756,1757,752,755,756,2040,1591,762,1766,1769,2059,692,243,2109,236,226,232,233,235,2110,1788,1791,2020,1761,1762,1765,760,1540,1758,2052,2056,2055,2092,2093,2094,2096,2087,2104,2108,1580,1581,1582,1583,1584,2035,1574,1576,2119,704,707,708,738,744,745,746,748,739,413,414,417,418,421,711,408,409,410,687,440,443,1771,672,770,771] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.416,0.278,0.702]
select surf_pocket2, protein and id [975,993,1177,724,725,534,535,497,536,1332,376,382,1150,1168,1162,1159,1160,1170,1202,1198,1199,1200,1174,415,498,512,405,779,780,713,714,715,716,717,722,396,400,392,399,387,813,884,885,837,838,804,914,485,815,777,773,743] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.902,0.361,0.878]
select surf_pocket3, protein and id [1747,1748,1753,2065,1883,1884,1860,2128,2163,2161,1833,2185,2186,2062,2063,2125,2152,1724,2680,2514,2498,1744,1749,1730,2070,2071,2072,2073,2323,2233,2262,2263,2232,2064,2091,2550,2518,2522,2525,2341,2546,2547,2508,2510,1845,1847,1740,1742,1763] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.702,0.278,0.380]
select surf_pocket4, protein and id [438,446,447,457,458,435,463,465,467,1900,471,514,517,496,521,439,1787,515,516,552,1813,1814,1815,518,481] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.902,0.620,0.361]
select surf_pocket5, protein and id [439,1787,552,1811,1813,1815,1806,463,465,466,467,1897,1900,438,446,447,457,1861,1783,1844,1819,1862,1863,1864,1865,1866,1892] 
set surface_color,  pcol5, surf_pocket5 
   

deselect

orient
