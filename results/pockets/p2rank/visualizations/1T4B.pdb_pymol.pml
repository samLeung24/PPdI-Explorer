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

load "data/1T4B.pdb", protein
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

load "data/1T4B.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [4557,3842,4645,4646,4647,4564,4566,4679,3579,4471,4079,4105,4843,4844,4073,4075,4077,4107,4636,5480,4067,2914,5515,3835,3567,3570,3574,3578,3585,3602,3370,3373,3374,3357,3565,3568,5520,5517,5519,3837,3844,3848,3849,4469,4529,4463,4465,4528,4540,2359,2360,4559,4560,4457,4556,2394] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.365,0.702]
select surf_pocket2, protein and id [755,756,563,562,758,759,762,763,770,773,1260,1262,1256,1264,1266,97,101,103,2678,757,566,559,546,558,791,1031,767,768,1868,769,1038,1836,2669,1835,1026,2704,2709,1018,1019,1024,1294,1296,1646,1654,1658,1748,1749,5171,1755,2029,1745,1729,1746,2032,2033,5205,5204] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.361,0.361,0.902]
select surf_pocket3, protein and id [4511,4851,4854,4521,4510,2045,2046,4500,4504,1364,4855,4853,4858,4862,1693,4175,4856,4857,2040,2042,2043,2044,1700,1710,2435,1225,2074,2051] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.365,0.278,0.702]
select surf_pocket4, protein and id [5270,1559,1560,4869,1555,1552,1580,1581,1582,1557,4863,1691,1694,1695,1696,4867,4868,1385,4151,5249] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.576,0.361,0.902]
select surf_pocket5, protein and id [4506,4507,4391,4392,4393,4363,2438,2459,2458,4371,2440,4368,4370,4366,2437,4512,2052,2056,2059,4502,4505,1364,1340,4196] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.533,0.278,0.702]
select surf_pocket6, protein and id [4828,3855,4032,4649,4651,4680,4681,4642,3852,3853,3857,3858,3863,4911,3884,4801,4020,4804,4805,4811,4018] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.792,0.361,0.902]
select surf_pocket7, protein and id [1043,1044,1208,2100,1207,1209,1073,1990,1870,2017,1221,2002,2003,1838,1994,2000] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.702]
select surf_pocket8, protein and id [1262,1256,1268,96,97,101,103,2678,757,1271,1275,93,552,85,86,87,89,59,546,57,2669] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.792]
select surf_pocket9, protein and id [57,556,85,76,78,306,294,299,300,56,280,54,433,74,79,289,293,80,314,557] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.533]
select surf_pocket10, protein and id [2914,2904,2907,4086,2900,2897,2898,2908,3357,4087,4082,4092,4095,4077,4079] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.361,0.576]
select surf_pocket11, protein and id [2889,2891,2892,3125,2867,3091,3367,3100,3103,3104,3105,2885,2868,3368,3110,2882,2879,2877] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.278,0.365]
select surf_pocket12, protein and id [2462,2068,4337,119,2464,143,144,145,4336,4308,4346,4371,4339,4342,4343,4345] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.361,0.361]
select surf_pocket13, protein and id [1525,1560,5268,4879,5273,5274,5275,5496,5497,1500,1501,2930,2931,2955,1531,1532,1526,2956,2962] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.365,0.278]
select surf_pocket14, protein and id [5376,5377,1809,1852,1854,1797,1881,1877,1878,1849] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.902,0.576,0.361]
select surf_pocket15, protein and id [1184,5416,4951,2604,2605,3995,2141] 
set surface_color,  pcol15, surf_pocket15 
set_color pcol16 = [0.702,0.533,0.278]
select surf_pocket16, protein and id [4688,4692,4689,4693,4660,4663,4697,4665,4666,4668,2566,4608,4620] 
set surface_color,  pcol16, surf_pocket16 
set_color pcol17 = [0.902,0.792,0.361]
select surf_pocket17, protein and id [4179,4211,4205,4207,1394,1396,1400,1368] 
set surface_color,  pcol17, surf_pocket17 
set_color pcol18 = [0.702,0.702,0.278]
select surf_pocket18, protein and id [3693,5082,4746,4743,4742,3944,3935,3943,3947] 
set surface_color,  pcol18, surf_pocket18 
   

deselect

orient
