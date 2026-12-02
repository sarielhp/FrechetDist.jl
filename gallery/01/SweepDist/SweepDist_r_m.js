FD_DATA["SweepDist_r_m"] = {mode: "leash", vertices: true, seconds: 20.0,
P: [0,0,10000,0],
Q: [0,375,4500,375,5000,3375,5500,375,10000,375],
p: [0,0,0,0,4500,0,5000,0,5500,0,10000,0],
q: [0,375,0,375,4500,375,5000,3375,5500,375,10000,375]};
FDPlayer.create("SweepDist_r_m", FD_DATA["SweepDist_r_m"]);
