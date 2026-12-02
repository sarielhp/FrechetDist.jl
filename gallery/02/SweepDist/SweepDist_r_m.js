FD_DATA["SweepDist_r_m"] = {mode: "leash", vertices: true, seconds: 20.0,
P: [0,0,10000,0],
Q: [0,5000,2000,1000,3000,4000,5000,1500,10000,1500],
p: [0,0,0,0,2000,0,3000,0,5000,0,10000,0],
q: [0,5000,2000,1000,2000,1000,3000,4000,5000,1500,10000,1500]};
FDPlayer.create("SweepDist_r_m", FD_DATA["SweepDist_r_m"]);
