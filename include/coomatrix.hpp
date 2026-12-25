#ifndef COOMATRIX_HPP
#define COOMATRIX_HPP

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <iomanip>
#include <iostream>
#include <tuple>
#include <utility>
#include <vector>

#include "smallvector.hpp"

class CooMatrix {
public:
    using Triplet = std::tuple<int, int, double>;

private:
    std::vector<Triplet> data;
    int nr = 0;
    int nc = 0;

public:
    friend class Csr;

    CooMatrix(int nr0, int nc0) : nr(nr0), nc(nc0) {}

    [[nodiscard]] friend int NbRow(const CooMatrix& m) { return m.nr; }
    [[nodiscard]] friend int NbCol(const CooMatrix& m) { return m.nc; }

    void push_back(int j, int k, double v) {
        assert(j >= 0 && j < nr && k >= 0 && k < nc);
        data.emplace_back(j, k, v);
    }

    void reserve(std::size_t n) {
        data.reserve(n);
    }

    [[nodiscard]] std::size_t dataSize() const {
        return data.size();
    }

    // Sort triplets and sum duplicate entries
    void Sort(const std::function<bool(const Triplet&, const Triplet&)>& comp = std::less<Triplet>{}) {
        if (data.empty()) return;

        std::sort(data.begin(), data.end(), comp);
        std::vector<Triplet> newdata;
        newdata.reserve(data.size());
        newdata.push_back(data[0]);

        for (std::size_t i = 1; i < data.size(); ++i) {
            if (std::get<0>(newdata.back()) == std::get<0>(data[i]) &&
                std::get<1>(newdata.back()) == std::get<1>(data[i])) {
                std::get<2>(newdata.back()) += std::get<2>(data[i]);
            } else {
                newdata.push_back(data[i]);
            }
        }
        data = std::move(newdata);
    }

    CooMatrix& operator+=(const CooMatrix& m) {
        assert(nr == m.nr && nc == m.nc);
        data.insert(data.end(), m.data.begin(), m.data.end());
        Sort();
        return *this;
    }

    friend CooMatrix operator+(CooMatrix m1, const CooMatrix& m2) {
        return m1 += m2;
    }

    friend CooMatrix operator*(CooMatrix m1, CooMatrix m2) {
        assert(NbCol(m1) == NbRow(m2));
        auto colMajorComp = [](const Triplet& a, const Triplet& b) {
            return (std::get<1>(a) < std::get<1>(b)) ||
                   (std::get<1>(a) == std::get<1>(b) && std::get<0>(a) < std::get<0>(b));
        };

        m1.Sort(colMajorComp);
        m2.Sort();

        CooMatrix m3(NbRow(m1), NbCol(m2));
        const auto& data1 = m1.data;
        const auto& data2 = m2.data;

        auto beg1 = data1.begin();
        auto beg2 = data2.begin();

        while (beg1 != data1.end() && beg2 != data2.end()) {
            if (std::get<1>(*beg1) < std::get<0>(*beg2)) {
                ++beg1;
            } else if (std::get<1>(*beg1) > std::get<0>(*beg2)) {
                ++beg2;
            } else {
                auto end1 = beg1;
                while (end1 != data1.end() && std::get<1>(*end1) == std::get<1>(*beg1)) {
                    ++end1;
                }

                auto end2 = beg2;
                while (end2 != data2.end() && std::get<0>(*end2) == std::get<0>(*beg2)) {
                    ++end2;
                }

                for (auto it1 = beg1; it1 != end1; ++it1) {
                    for (auto it2 = beg2; it2 != end2; ++it2) {
                        m3.push_back(std::get<0>(*it1),
                                     std::get<1>(*it2),
                                     std::get<2>(*it1) * std::get<2>(*it2));
                    }
                }
                beg1 = end1;
                beg2 = end2;
            }
        }
        m3.Sort();
        return m3;
    }

    [[nodiscard]] std::vector<double> operator*(const std::vector<double>& u) const {
        assert(u.size() == static_cast<std::size_t>(nc));
        std::vector<double> b(nr, 0.0);
        for (const auto& [j, k, mjk] : data) {
            b[j] += mjk * u[k];
        }
        return b;
    }

    [[nodiscard]] std::vector<R3> operator*(const std::vector<R3>& u) const {
        assert(u.size() == static_cast<std::size_t>(nc));
        std::vector<R3> b(nr, R3{0.0});
        for (const auto& [j, k, mjk] : data) {
            b[j] += mjk * u[k];
        }
        return b;
    }

    // Apply homogeneous Dirichlet boundary conditions via pseudo-elimination
    void PseudoEliminate(const std::vector<int>& I) {
        assert(nr == nc);
        std::vector<bool> belongs(nr, false);
        for (int idx : I) {
            assert(idx >= 0 && idx < nr);
            belongs[idx] = true;
        }

        std::vector<Triplet> newdata;
        newdata.reserve(data.size());
        for (const auto& [j, k, v] : data) {
            if (belongs[j] || belongs[k]) {
                newdata.emplace_back(j, k, (j == k) ? 1.0 : 0.0);
            } else {
                newdata.emplace_back(j, k, v);
            }
        }
        data = std::move(newdata);
    }

    friend std::ostream& operator<<(std::ostream& o, const CooMatrix& m) {
        std::vector<double> ddata(static_cast<std::size_t>(m.nr) * m.nc, 0.0);
        for (const auto& [j, k, v] : m.data) {
            ddata[static_cast<std::size_t>(j) * m.nc + k] += v;
        }
        for (int j = 0; j < m.nr; ++j) {
            for (int k = 0; k < m.nc; ++k) {
                o << std::setw(10) << ddata[static_cast<std::size_t>(j) * m.nc + k] << "\t";
            }
            o << "\n";
        }
        return o;
    }
};

#endif // COOMATRIX_HPP
