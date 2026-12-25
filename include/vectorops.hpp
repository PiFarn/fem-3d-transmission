#ifndef VECTOROPS_HPP
#define VECTOROPS_HPP

#include <cassert>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <numeric>
#include <vector>

inline std::ostream& operator<<(std::ostream& o, const std::vector<double>& v) {
    for (std::size_t j = 0; j < v.size(); ++j) {
        o << v[j] << (j + 1 < v.size() ? "\t" : "");
    }
    return o;
}

inline std::vector<double>& operator+=(std::vector<double>& u, const std::vector<double>& v) {
    assert(u.size() == v.size());
    for (std::size_t j = 0; j < u.size(); ++j) {
        u[j] += v[j];
    }
    return u;
}

inline std::vector<double> operator+(std::vector<double> u, const std::vector<double>& v) {
    return u += v;
}

inline std::vector<double>& operator-=(std::vector<double>& u, const std::vector<double>& v) {
    assert(u.size() == v.size());
    for (std::size_t j = 0; j < u.size(); ++j) {
        u[j] -= v[j];
    }
    return u;
}

inline std::vector<double> operator-(std::vector<double> u, const std::vector<double>& v) {
    return u -= v;
}

inline std::vector<double> operator*(double alpha, std::vector<double> u) {
    for (auto& val : u) {
        val *= alpha;
    }
    return u;
}

inline std::vector<double> operator/(std::vector<double> u, double alpha) {
    for (auto& val : u) {
        val /= alpha;
    }
    return u;
}

[[nodiscard]] inline double Dot(const std::vector<double>& u, const std::vector<double>& v) {
    assert(u.size() == v.size());
    return std::inner_product(u.begin(), u.end(), v.begin(), 0.0);
}

[[nodiscard]] inline double operator,(const std::vector<double>& u, const std::vector<double>& v) {
    return Dot(u, v);
}

[[nodiscard]] inline double sqNorm(const std::vector<double>& b) {
    return Dot(b, b);
}

[[nodiscard]] inline double Norm(const std::vector<double>& u) {
    return std::sqrt(sqNorm(u));
}

template <typename Matrix>
[[nodiscard]] inline double Norm(const Matrix& A, const std::vector<double>& u) {
    return std::sqrt(Dot(A * u, u));
}

#endif // VECTOROPS_HPP
