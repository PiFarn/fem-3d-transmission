#ifndef ELT_HPP
#define ELT_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>

#include "smallvector.hpp"

template <std::size_t N>
class Elt {
private:
    std::array<int, N + 1> idx{};
    const std::vector<R3>* nodes = nullptr;

public:
    template <std::size_t>
    friend class Elt;

    Elt() { idx.fill(-1); }

    explicit Elt(const std::vector<R3>* nodes_ptr) : nodes(nodes_ptr) {
        idx.fill(-1);
    }

    void BindNodes(const std::vector<R3>* nodes_ptr) {
        nodes = nodes_ptr;
    }

    void Set(int node_idx, std::size_t j) {
        assert(j < N + 1);
        idx[j] = node_idx;
    }

    void Set(const R3& x0, std::size_t j) {
        assert(nodes != nullptr && j < N + 1);
        idx[j] = static_cast<int>(&x0 - nodes->data());
    }

    [[nodiscard]] int Index(std::size_t j) const {
        return idx[j % (N + 1)];
    }

    [[nodiscard]] const std::array<int, N + 1>& Indices() const {
        return idx;
    }

    [[nodiscard]] const R3& operator[](std::size_t j) const {
        assert(nodes != nullptr);
        int id = idx[j % (N + 1)];
        assert(id >= 0 && static_cast<std::size_t>(id) < nodes->size());
        return (*nodes)[id];
    }

    [[nodiscard]] bool operator<(const Elt<N>& e) const {
        return idx < e.idx;
    }

    [[nodiscard]] bool operator==(const Elt<N>& e) const {
        return idx == e.idx;
    }

    [[nodiscard]] std::vector<Elt<N - 1>> Faces() const {
        std::vector<Elt<N - 1>> faces(N + 1, Elt<N - 1>(nodes));
        for (std::size_t f = 0; f < N + 1; ++f) {
            for (std::size_t k = 0; k < N; ++k) {
                faces[f].Set(idx[(f + k + 1) % (N + 1)], k);
            }
            std::sort(faces[f].idx.begin(), faces[f].idx.end());
        }
        return faces;
    }

    friend std::ostream& operator<<(std::ostream& o, const Elt<N>& e) {
        for (std::size_t j = 0; j < N + 1; ++j) {
            o << e[j] << "\n";
        }
        return o;
    }

    friend double Diam(const Elt<N>& e) {
        double d = 0.0;
        for (std::size_t j = 0; j < N; ++j) {
            for (std::size_t k = j + 1; k < N + 1; ++k) {
                d = std::max(d, Norm(e[j] - e[k]));
            }
        }
        return d;
    }
};

using Elt1D = Elt<1>;
using Elt2D = Elt<2>;
using Elt3D = Elt<3>;

[[nodiscard]] inline Real Vol(const Elt3D& e) {
    R3 u1 = e[1] - e[0];
    R3 u2 = e[2] - e[0];
    R3 u3 = e[3] - e[0];
    return std::abs(Dot(u1, Vprod(u2, u3)) / 6.0);
}

[[nodiscard]] inline Real Vol(const Elt2D& e) {
    R3 u1 = e[1] - e[0];
    R3 u2 = e[2] - e[0];
    return Norm(Vprod(u1, u2)) / 2.0;
}

#endif // ELT_HPP
