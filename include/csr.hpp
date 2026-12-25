#ifndef CSR_HPP
#define CSR_HPP

#include <cassert>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

#include "coomatrix.hpp"

class Csr {
public:
    using ColVal = std::pair<int, double>;

private:
    int nr = 0;
    int nc = 0;
    std::vector<int> row;
    std::vector<ColVal> data;

public:
    Csr() : row(1, 0) {}

    Csr(int nr0, int nc0) : nr(nr0), nc(nc0), row(nr0 + 1, 0) {}

    // Build CSR matrix from a row-sorted CooMatrix
    explicit Csr(const CooMatrix& m) : nr(NbRow(m)), nc(NbCol(m)), row(nr + 1, 0) {
        data.reserve(m.data.size());
        auto itr = m.data.begin();
        for (int r = 0; r < nr; ++r) {
            row[r + 1] = row[r];
            while (itr != m.data.end() && std::get<0>(*itr) == r) {
                data.emplace_back(std::get<1>(*itr), std::get<2>(*itr));
                ++row[r + 1];
                ++itr;
            }
        }
        data.shrink_to_fit();
    }

    [[nodiscard]] friend int NbRow(const Csr& m) { return m.nr; }
    [[nodiscard]] friend int NbCol(const Csr& m) { return m.nc; }

    [[nodiscard]] std::vector<double> operator*(const std::vector<double>& u) const {
        assert(u.size() == static_cast<std::size_t>(nc));
        std::vector<double> b(nr, 0.0);
        for (int r = 0; r < nr; ++r) {
            double sum = 0.0;
            for (int j = row[r]; j < row[r + 1]; ++j) {
                sum += data[j].second * u[data[j].first];
            }
            b[r] = sum;
        }
        return b;
    }

    [[nodiscard]] double operator()(int j, int k) const {
        assert(j >= 0 && j < nr && k >= 0 && k < nc);
        for (int i = row[j]; i < row[j + 1]; ++i) {
            if (data[i].first == k) {
                return data[i].second;
            }
        }
        return 0.0;
    }

    friend Csr operator*(const Csr& A, const Csr& B) {
        assert(NbCol(A) == NbRow(B));
        Csr P(NbRow(A), NbCol(B));
        P.data.reserve(A.data.size());
        std::map<int, double> Pmap;

        for (int L = 0; L < NbRow(A); ++L) {
            for (int j = A.row[L]; j < A.row[L + 1]; ++j) {
                int colA = A.data[j].first;
                double valA = A.data[j].second;
                for (int l = B.row[colA]; l < B.row[colA + 1]; ++l) {
                    Pmap[B.data[l].first] += valA * B.data[l].second;
                }
            }
            for (const auto& [col, val] : Pmap) {
                if (val != 0.0) {
                    P.data.emplace_back(col, val);
                    P.row[L + 1] += 1;
                }
            }
            Pmap.clear();
            P.row[L + 1] += P.row[L];
        }
        return P;
    }

    friend std::ostream& operator<<(std::ostream& o, const Csr& m) {
        for (int i = 0; i < m.nr; ++i) {
            for (int j = 0; j < m.nc; ++j) {
                o << std::setw(10) << m(i, j) << "\t";
            }
            o << "\n";
        }
        return o;
    }
};

#endif // CSR_HPP
