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

load "data/1T4D.pdb", protein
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

load "data/1T4D.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [4073,3570,3574,3578,3573,3585,3566,3567,3569,3579,4565,3568,2907,2914,4075,4844,4071,4074,4067,3373,3374,3369,3370,3357,4647,3837,3602,3842,4679,3849,3844,5481,3835,5515,5517,5520,4557,4645,4646] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.341,0.702]
select surf_pocket2, protein and id [1256,96,103,1038,1261,1262,2670,759,763,1031,1868,1033,2704,2706,2708,2709,1024,1026,756,758,791,101,546,558,559,552,757,562,89,93,97,86,1834,1835,1836,1268,1275,1266,1746,2033] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.424,0.361,0.902]
select surf_pocket3, protein and id [1700,1710,4854,4855,4857,2043,2044,2045,2046,2040,2042,4511,4521,4851,4852,4853,2051] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.435,0.278,0.702]
select surf_pocket4, protein and id [4468,4470,4529,4075,4842,4844,4071,4074,4552,4540,2360,4559,2394,4563,4073,4465,4105,4107,4457,4077,4557,4645,4646] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.698,0.361,0.902]
select surf_pocket5, protein and id [1729,1741,1746,1748,1749,1752,5170,2031,1657,1718,2033,1715,1717,1754,1294,1264,1266,1296,5205,1654,5171,1652,1646,1834,1835,1261,1262] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.651,0.278,0.702]
select surf_pocket6, protein and id [2052,2459,4506,4507,4505,2458,2056,2057,2058,2046,1332,1364,4392,4393,4196,4502,4370,4364,4366,1340] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.824]
select surf_pocket7, protein and id [2000,2001,2002,2004,1838,2017,1073,1207,1209,1990,1992,1993,1994,1995,1840,1208,2100,1052,1869,1870,1831,1041,1042,1043,1044,1046,1074] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.533]
select surf_pocket8, protein and id [4805,4811,4806,4801,4018,4032,3854,3855,4911,4020,3884,3857,3858,3863,4681,4680,4828,4642] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.545]
select surf_pocket9, protein and id [1580,1582,1691,1385,1581,1555,5248,5249,4857,1696,1694,4863,1559,5269,5270,5243,5244,4143,1552,4867,4868,4869] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.318]
select surf_pocket10, protein and id [3995,3998,5416,2605,2141,4949,4951,5414,1175,1182,1184,1187,5381] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.451,0.361]
select surf_pocket11, protein and id [1526,4879,5273,5275,5497,2962,2963,2930,2955,1497,1525,1528,1532,1498,1534] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.459,0.278]
select surf_pocket12, protein and id [144,145,2068,4336,4337,2462,2464,2685,4339,4343,4344] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.729,0.361]
select surf_pocket13, protein and id [294,299,557,300,80,57,556,56,289,555] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.675,0.278]
select surf_pocket14, protein and id [3359,2939,2872,2875] 
set surface_color,  pcol14, surf_pocket14 
   

deselect

orient
