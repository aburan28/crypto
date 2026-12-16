#pragma once

#include "ulmer_arithmetic.hpp"

#include <random>

using Projective = std::array<F,3>;
using Line = std::array<int,3>;

inline Projective coordinates(const Field& f, const Point& point) {
    return point.infinity ? Projective{f.of(0), f.of(0), f.of(1)}
                          : Projective{f.of(1), point.x, point.y};
}

inline Projective cross(const Field& f, const Projective& a, const Projective& b) {
    Projective c;
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        c[i] = f.sub(f.mul(a[j], b[k]), f.mul(a[k], b[j]));
    }
    return c;
}

inline Line rational_projective(const Field& f, Projective form) {
    for (const auto& entry : form) {
        if (entry == f.of(0)) continue;
        const F inverse = f.inv(entry);
        Line line{};
        for (int i = 0; i < 3; ++i) {
            const F value = f.mul(form[i], inverse);
            const PauseFieldCount check(f.fast);
            assert(value == f.of(value[0]));
            line[i] = value[0];
        }
        return line;
    }
    assert(false);
    return {};
}

inline bool incident(const Field& f, const Line& a, const Line& b) {
    return f.m(std::int64_t(a[0]) * b[0] + std::int64_t(a[1]) * b[1]
               + std::int64_t(a[2]) * b[2]) == 0;
}

inline F section_value(const Field& f, const Line& line, const Point& at) {
    return f.add(f.of(line[0]), f.add(f.mul(f.of(line[1]), at.x),
                                     f.mul(f.of(line[2]), at.y)));
}

inline Line pencil_center(const Field& f, const Point& X, const Point& X2) {
    const auto chord = cross(f,coordinates(f,X),coordinates(f,X2));
    Projective conjugate;
    for (int i = 0; i < 3; ++i) conjugate[i] = f.frobenius(chord[i]);
    return rational_projective(f,cross(f,chord,conjugate));
}

inline Line random_external_center(const Curve& curve, const Line& surface, std::mt19937_64& rng) {
    const Field& f = curve.f;
    std::uniform_int_distribution<int> coordinate(0,f.p-1);
    if (surface[0] == 0) return {0,1,coordinate(rng)};
    for (;;) {
        const int x = coordinate(rng), y = coordinate(rng);
        if (!curve.on({f.of(x),f.of(y),false})) return {1,x,y};
    }
}


inline int plane_cubic(const Curve& curve, const Line& point) {
    const auto [z,x,y] = point;
    return curve.f.m(1LL*y*y*z - 1LL*x*x*x
                     - 1LL*curve.a2[0]*x*x*z - 1LL*curve.a4[0]*x*z*z);
}
