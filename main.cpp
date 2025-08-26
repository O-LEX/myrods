#include <iostream>
#include <Eigen/Dense>
#include <Eigen/Geometry>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

void printQuaternion(const Eigen::Quaterniond& q, const char* format = "%.4f") {
    std::cout << "{" << q.x() << ", " << q.y() << ", " << q.z() << ", " << q.w() << "}";
    
    // Convert to Euler angles for display
    Eigen::Vector3d euler = q.toRotationMatrix().eulerAngles(0, 1, 2);
    euler = euler * 180.0 / M_PI;  // Convert to degrees
    std::cout << ", euler: {" << euler.x() << ", " << euler.y() << ", " << euler.z() << "} deg" << std::endl;
}

int main() {
    std::cout << "Testing Eigen Quaternion implementation..." << std::endl;
    
    // Test basic construction
    Eigen::Quaterniond r1 = Eigen::Quaterniond::Identity();
    std::cout << "Identity quaternion: ";
    printQuaternion(r1);
    
    // Test angle-axis construction
    Eigen::Vector3d axis(0, 0, 1);  // Z-axis
    Eigen::Quaterniond r2(Eigen::AngleAxisd(90.0 * M_PI / 180.0, axis));
    std::cout << "90 degree rotation around Z: ";
    printQuaternion(r2);
    
    // Test vector rotation
    Eigen::Vector3d vec(1, 0, 0);  // X-axis vector
    Eigen::Vector3d rotated = r2 * vec;
    std::cout << "Rotated vector: (" << rotated.x() << ", " << rotated.y() << ", " << rotated.z() << ")" << std::endl;
    
    // Test euler angles
    Eigen::Matrix3d rotMatrix;
    rotMatrix = Eigen::AngleAxisd(30 * M_PI / 180.0, Eigen::Vector3d::UnitX()) *
                Eigen::AngleAxisd(45 * M_PI / 180.0, Eigen::Vector3d::UnitY()) *
                Eigen::AngleAxisd(60 * M_PI / 180.0, Eigen::Vector3d::UnitZ());
    Eigen::Quaterniond r3(rotMatrix);
    std::cout << "Euler angles (30, 45, 60) deg: ";
    printQuaternion(r3);
    
    std::cout << "All tests completed!" << std::endl;
    return 0;
}
