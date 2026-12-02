FD_DATA["SweepDist"] = {mode: "leash", vertices: true, seconds: 20.0,
P: [0,0,10000,0],
Q: [0,500,10000,500,0,1000,10000,1000],
p: [0,0,0,0,10000,0,0,0,10000,0],
q: [0,500,0,500,10000,500,0,1000,10000,1000]};
FDPlayer.create("SweepDist", FD_DATA["SweepDist"]);
