import math, os, sys
_root = os.path.join(os.path.dirname(__file__), '..', '..')
sys.path.insert(0, os.path.join(_root, 'build'))
sys.path.insert(0, os.path.join(_root, 'src'))

import ikdh

pi = math.pi

# --- define robot from DH ---
robot = ikdh.Robot()
robot.define_dh(
    a     = [0.000, 0.444, 0.110, 0.000, 0.080, 0.000],
    d     = [0.265, 0.000, 0.000, 0.470, 0.000, 0.101],
    alpha = [-pi/2,     0, -pi/2,  pi/2, -pi/2,     0],
    theta = [    0, -pi/2,     0,     0,     0,    pi],
    limits = [(-180, 180)] * 6,
)

# --- forward kinematics ---
q = [0, -90, 0, -90, 0, 0]
T = robot.forward_kinematics(q)

# --- inverse kinematics ---
target    = ikdh.pose_from_xyzrpw(200, 0, 600, 0, 90, 0)
solutions = robot.inverse_kinematics(target)
for s in solutions:
    print(s.round(3), "err =", ikdh.error(target, robot.forward_kinematics(s)))

# --- jacobian / manipulability ---
J  = robot.jacobian(q)
mu = robot.manipulability(J)

# --- screw jacobian ---
Jb = robot.screw_jacobian(q, frame=6)

# --- motion ---
path_L = robot.moveL(T, target, solutions[0], n_points=20)
path_J = robot.moveJ(q, solutions[0], n_points=20)

# --- load from yaml ---
robot2    = ikdh.load_robot("robots/ur5e.yaml")
T2        = robot2.forward_kinematics([0, -90, 90, -90, -90, 0])
solutions2 = robot2.inverse_kinematics(ikdh.pose_from_xyzrpw(400, 0, 500, 0, 180, 0))
