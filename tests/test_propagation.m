function test_propagation
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
global mu
mu = 398600;
r = 7000;
v = sqrt(mu/r);
quarter = (pi/2)*sqrt(r^3/mu);
[R,V] = rv_from_r0v0([r 0 0],[0 v 0],quarter);
assert(norm(R-[0 r 0]) < 1e-5);
assert(norm(V-[-v 0 0]) < 1e-8);
R0 = [1600 5310 3800];
V0 = [-7.350 0.4600 2.470];
[R,V] = rv_from_r0v0(R0,V0,3200);
energy = @(x,u) dot(u,u)/2-mu/norm(x);
assert(abs(energy(R,V)-energy(R0,V0)) < 1e-7);
assert(norm(cross(R,V)-cross(R0,V0)) < 1e-5);
[Rback,Vback] = rv_from_r0v0(R,V,-3200);
assert(norm(Rback-R0) < 1e-4);
assert(norm(Vback-V0) < 1e-7);
disp('Orbit propagation checks passed.');
end
