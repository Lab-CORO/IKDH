#include <robot.h>
#include <ikdh.h>
#include <cmath>
#include <cstdio>

#ifndef ROBOTS_DIR
#  define ROBOTS_DIR "robots"
#endif

int main()
{
    const double pi = M_PI;

    // --- define robot from DH ---
    IKDH::Robot robot;
    robot.defineDH(
        {0.000, 0.444, 0.110, 0.000, 0.080, 0.000},
        {0.265, 0.000, 0.000, 0.470, 0.000, 0.101},
        {-pi/2,     0, -pi/2,  pi/2, -pi/2,     0},
        {    0, -pi/2,     0,     0,     0,    pi},
        IKDH::JointLimits({{-180,180},{-180,180},{-180,180},{-180,180},{-180,180},{-180,180}})
    );

    // --- forward kinematics ---
    IKDH::JointConfig q = {0, -90, 0, -90, 0, 0};
    IKDH::Transform T = robot.forwardKinematics(q);

    // --- inverse kinematics ---
    IKDH::Transform target = IKDH::poseFromXYZRPW(200, 0, 600, 0, 90, 0);
    auto solutions = robot.inverseKinematics(target);
    for (const auto& s : solutions) {
        double err = IKDH::error(target, robot.forwardKinematics(s));
        for (double v : s) printf("  %7.3f", v);
        printf("   err = %.1e\n", err);
    }

    // --- jacobian / manipulability ---
    IKDH::Matrix6 J  = robot.jacobian(q);
    double        mu = robot.manipulability(J);

    // --- screw jacobian ---
    IKDH::Matrix6 Jb = robot.screwJacobian(q, 6);

    // --- motion ---
    auto path_L = robot.moveL(T, target, solutions[0], 20);
    auto path_J = robot.moveJ(q, solutions[0], 20);

    // --- load from yaml ---
    IKDH::Robot robot2 = IKDH::Robot::loadYAML(ROBOTS_DIR "/ur5e.yaml");
    IKDH::Transform T2 = robot2.forwardKinematics({0, -90, 90, -90, -90, 0});
    auto solutions2 = robot2.inverseKinematics(IKDH::poseFromXYZRPW(400, 0, 500, 0, 180, 0));

    return 0;
}
