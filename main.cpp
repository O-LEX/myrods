#include <iostream>
#include "Rotor.h"

int main() {
    std::cout << "Testing Rotor implementation..." << std::endl;
    
    // Test basic construction
    Rotor r1 = Rotor::identity();
    std::cout << "Identity rotor: ";
    print(r1);
    
    // Test angle-axis construction
    glm::vec3 axis(0, 0, 1);  // Z-axis
    Rotor r2 = Rotor::angleAxisDeg(90.0f, axis);
    std::cout << "90 degree rotation around Z: ";
    print(r2);
    
    // Test vector rotation
    glm::vec3 vec(1, 0, 0);  // X-axis vector
    glm::vec3 rotated = r2 * vec;
    std::cout << "Rotated vector: (" << rotated.x << ", " << rotated.y << ", " << rotated.z << ")" << std::endl;
    
    // Test euler angles
    Rotor r3 = Rotor::eulerAnglesDeg(30, 45, 60);
    std::cout << "Euler angles (30, 45, 60) deg: ";
    print(r3);
    
    std::cout << "All tests completed!" << std::endl;
    return 0;
}
