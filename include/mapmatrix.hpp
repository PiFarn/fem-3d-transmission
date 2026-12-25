#ifndef MAPMATRIX_HPP
#define MAPMATRIX_HPP

#include <cassert>
#include <chrono>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include "vectorops.hpp"

template <typename T>
[[nodiscard]] inline double ToSeconds(T t) {
    return std::chrono::duration_cast<std::chrono::microseconds>(t).count() / 1e6;
}

inline auto Now = std::chrono::high_resolution_clock::now;

class MapMatrix {
private:
    using N2 = std::pair<int, int>;
    std::map<N2, double> data;
    int nr = 0;
    int nc = 0;

public:
    MapMatrix(int nr0, int nc0) : nr(nr0), nc(nc0) {}

    double& operator()(int j, int k) {
        return data[N2(j, k)];
    }

    [[nodiscard]] double operator()(int j, int k) const {
        auto it = data.find(N2(j, k));
        return (it == data.end()) ? 0.0 : it->second;
    }

    [[nodiscard]] friend int NbRow(const MapMatrix& m) { return m.nr; }
    [[nodiscard]] friend int NbCol(const MapMatrix& m) { return m.nc; }

    friend std::ostream& operator<<(std::ostream& o, const MapMatrix& m) {
        for (int j = 0; j < m.nr; ++j) {
            for (int k = 0; k < m.nc; ++k) {
                o << m(j, k) << "\t";
            }
            o << "\n";
        }
        return o;
    }

    [[nodiscard]] std::vector<double> operator*(const std::vector<double>& u) const {
        assert(u.size() == static_cast<std::size_t>(nc));
        std::vector<double> b(nr, 0.0);
        for (const auto& [coord, mjk] : data) {
            b[coord.first] += mjk * u[coord.second];
        }
        return b;
    }
};

// Conjugate Gradient (CG) iterative solver
template <typename Matrix>
void CG(const Matrix& A,
        const std::vector<double>& b,
        std::vector<double>& x,
        double tol = 1e-6,
        int maxit = 1000) {
    std::cout << "\nCG(Matrix, b, x, tol=" << tol << ", maxit=" << maxit << ")\n";
    assert(b.size() == static_cast<std::size_t>(NbRow(A)));
    assert(NbRow(A) == NbCol(A));

    x.assign(b.size(), 0.0);
    double nr = Norm(b);
    if (nr == 0.0) return;
    const double epsilon = tol * nr;

    auto start = Now();

    std::vector<double> p = b;
    std::vector<double> r = b;
    std::vector<double> Ap = A * p;
    double pAp = Dot(p, Ap);
    int nit = 0;

    while (nr > epsilon && nit < maxit) {
        double alpha = (nr * nr) / pAp;
        x += alpha * p;
        r -= alpha * Ap;
        double nr_new = Norm(r);
        double beta = (nr_new * nr_new) / (nr * nr);
        nr = nr_new;

        p = r + beta * p;
        Ap = A * p;
        pAp = Dot(p, Ap);

        ++nit;
        if (nit % 20 == 0) {
            std::cout << "nit:\t" << nit << "\tres:\t" << std::scientific << nr << std::fixed << "\n";
        }
    }

    auto stop = Now();
    std::cout << "CG converged in " << nit << " iterations (" << ToSeconds(stop - start) << " s)\n\n";
}

#endif // MAPMATRIX_HPP
