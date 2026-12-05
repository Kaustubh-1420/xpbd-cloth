#pragma once
#include <cmath>

namespace xpbd {

// A plain 3-vector of doubles. An aggregate: no constructors, so it can be built
// with braces, e.g. Vec3{0.0, -9.81, 0.0}, and it copies as cheaply as three doubles.
struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    // Compound operators modify *this and return a reference to it, so a += b += c works
    // the same way it does for built-in numbers.
    constexpr Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    constexpr Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
};

// Binary operators are free functions built on the compound ones. Taking `a` by value
// gives us a copy to modify and return.
constexpr Vec3 operator+(Vec3 a, const Vec3& b) { a += b; return a; }
constexpr Vec3 operator-(Vec3 a, const Vec3& b) { a -= b; return a; }
constexpr Vec3 operator-(const Vec3& a) { return {-a.x, -a.y, -a.z}; }
constexpr Vec3 operator*(Vec3 a, double s) { a *= s; return a; }
constexpr Vec3 operator*(double s, Vec3 a) { a *= s; return a; }
constexpr Vec3 operator/(Vec3 a, double s) { a *= 1.0 / s; return a; }

constexpr double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

constexpr Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// Not constexpr: std::sqrt is only constexpr from C++26.
inline double length(const Vec3& a) { return std::sqrt(dot(a, a)); }

}  // namespace xpbd
