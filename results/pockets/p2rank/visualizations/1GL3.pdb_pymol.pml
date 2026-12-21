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

load "data/1GL3.pdb", protein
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

load "data/1GL3.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [1266,1835,763,1868,1753,1754,1755,768,573,1256,1260,97,103,1261,1262,1264,1265,1267,1268,1038,1033,1037,756,1031,2667,2665,2704,2706,2709,89,1024,1026,791,544,545,546,757,755,759,762,563,564,562,552,559,566,1746,1834,1836,2033,1296,1241,2086,1743] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.341,0.702]
select surf_pocket2, protein and id [3842,3579,4679,4079,2897,4082,4086,4092,4093,4094,5487,5489,2904,2908,2914,5476,5517,3849,5515,5520,3844,3602,3837,3578,4636,2890,2892,2893,2891,3569,3370,3570,3574,3356,3357,3363,3373,3374,2888,2896,3566,3567,3568,3355,4052,4844,4073,4897,5478,4647,4557,5480,4067,4071,4072,4075,4076,4078,4077,4554,4560,4645,4646,4563,4564,4566] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.424,0.361,0.902]
select surf_pocket3, protein and id [89,4301,77,86,1271,1275,1276,1256,97,103,1262,1267,1268,1266,1281,1282,1283,78,79,85,80,81,82,57,546,552,556,557] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.435,0.278,0.702]
select surf_pocket4, protein and id [4019,4911,3885,4032,3854,3855,4642,4828,4018,4680,4817,4818,4016,4017,4813,4815,4020,4681,4801,4651,3863] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.698,0.361,0.902]
select surf_pocket5, protein and id [1207,1209,1044,1074,2017,2001,2100,2002,2000,1840,1990,1992,1993,1994,1052,1870] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.651,0.278,0.702]
select surf_pocket6, protein and id [74,78,79,85,68,80,81,82,280,289,293,60,57,546,299,556,557,86] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.824]
select surf_pocket7, protein and id [2920,2924,3181,2888,2881,2883,2890,3126,2949,2952,1485,1481,1482,1500,1535,3159,3161,3180,2982] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.533]
select surf_pocket8, protein and id [4552,4554,4463,4469,4105,4107,4457,4844,4557,4558,4842,4075,4528,4540,2394,4464,4465,4840] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.545]
select surf_pocket9, protein and id [1523,1501,2956,4879,5273,5495,5496,5497,2955,1528,1532,5275,2963,1560,1558,1559] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.318]
select surf_pocket10, protein and id [5270,1560,5269,5271,5249,1559,1581,1693,1695,1697,1696,1677,1582,1701,5248,4869,4867] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.451,0.361]
select surf_pocket11, protein and id [5416,4950,4951,3995,2603,2605,1184,1187,2139,2140] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.459,0.278]
select surf_pocket12, protein and id [2889,2867,2868,3367,3368,2891,3104,3110,3112,3117,2896,2879,3105,2880] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.729,0.361]
select surf_pocket13, protein and id [1125,1935,1106,1108,2271,1132,1133,1136,882,884] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.675,0.278]
select surf_pocket14, protein and id [1367,1368,1400,1394,1396,4179,1397,4205,4211,4207] 
set surface_color,  pcol14, surf_pocket14 
   

deselect

orient
