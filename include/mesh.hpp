#ifndef MESH_HPP
#define MESH_HPP

#include <cassert>
#include <cstddef>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "elt.hpp"

inline std::ostream& operator<<(std::ostream& o, const std::set<int>& tags) {
    o << "{ ";
    for (int tag : tags) {
        o << tag << " ";
    }
    return o << "}";
}

inline void Copy(const std::string& meshFileIn, const std::string& meshFileOut) {
    std::cout << "Copy(" << meshFileIn << ", " << meshFileOut << ")\n";
    std::ifstream infile(meshFileIn);
    std::ofstream outfile(meshFileOut);
    std::string line;

    while (std::getline(infile, line)) {
        outfile << line << "\n";
    }
}

template <std::size_t D>
class Mesh {
private:
    std::shared_ptr<std::vector<R3>> node;
    std::vector<Elt<D>> elt;

    static std::string GetElementKeyword() {
        if constexpr (D == 1) return "Edges";
        else if constexpr (D == 2) return "Triangles";
        else if constexpr (D == 3) return "Tetrahedra";
        else return "";
    }

    static std::string Trim(const std::string& s) {
        auto start = s.find_first_not_of(" \t\r\n");
        if (start == std::string::npos) return "";
        auto end = s.find_last_not_of(" \t\r\n");
        return s.substr(start, end - start + 1);
    }

public:
    Mesh() : node(std::make_shared<std::vector<R3>>()) {}

    template <typename ContElt>
    Mesh(std::shared_ptr<std::vector<R3>> node0, const ContElt& elt0)
        : node(std::move(node0)), elt(elt0.begin(), elt0.end()) {
        for (auto& e : elt) {
            e.BindNodes(node.get());
        }
    }

    [[nodiscard]] const std::vector<R3>& GetNode() const { return *node; }
    [[nodiscard]] const std::vector<Elt<D>>& GetElt() const { return elt; }

    [[nodiscard]] std::vector<int> Num(std::size_t j) const {
        const auto& indices = elt[j].Indices();
        return std::vector<int>(indices.begin(), indices.end());
    }

    [[nodiscard]] int NbNode() const { return static_cast<int>(node->size()); }
    [[nodiscard]] int NbElt() const { return static_cast<int>(elt.size()); }

    [[nodiscard]] const Elt<D>& operator[](std::size_t j) const {
        return elt[j];
    }

    void Load(const std::string& meshfile) {
        std::cout << "Mesh<" << D << ">.Load(" << meshfile << ")\n";
        std::ifstream file(meshfile);
        assert(file.is_open() && "Unable to open mesh file");

        std::string line;
        int nb_node = 0, nb_elt = 0;

        // Read vertices
        while (std::getline(file, line) && Trim(line) != "Vertices") {}
        file >> nb_node;
        node->resize(nb_node);
        std::getline(file, line);

        for (int j = 0; j < nb_node; ++j) {
            std::getline(file, line);
            std::istringstream iss(line);
            iss >> (*node)[j];
        }

        // Read elements
        const std::string eltType = GetElementKeyword();
        while (std::getline(file, line) && Trim(line) != eltType) {}
        file >> nb_elt;
        elt.assign(nb_elt, Elt<D>(node.get()));
        std::getline(file, line);

        for (int j = 0; j < nb_elt; ++j) {
            std::getline(file, line);
            std::istringstream iss(line);
            for (std::size_t k = 0; k < D + 1; ++k) {
                int jk = 0;
                iss >> jk;
                elt[j].Set(jk - 1, k);
            }
        }

        std::cout << "nb_node:\t" << NbNode() << "\n";
        std::cout << "nb_elt: \t" << NbElt() << "\n";
    }

    // Load only elements matching the given reference tags
    void Load(const std::string& filename, const std::set<int>& tags) {
        std::cout << "Mesh<" << D << ">.Load(" << filename << ", " << tags << ")\n";
        std::ifstream file(filename);
        assert(file.is_open() && "Unable to open mesh file");

        std::string line;
        int nb_node = 0, nb_elt = 0;

        while (std::getline(file, line) && Trim(line) != "Vertices") {}
        file >> nb_node;
        node->resize(nb_node);
        std::getline(file, line);

        for (int j = 0; j < nb_node; ++j) {
            std::getline(file, line);
            std::istringstream iss(line);
            iss >> (*node)[j];
        }

        const std::string eltType = GetElementKeyword();
        while (std::getline(file, line) && Trim(line) != eltType) {}
        file >> nb_elt;
        elt.clear();
        elt.reserve(nb_elt);
        std::getline(file, line);

        for (int j = 0; j < nb_elt; ++j) {
            std::getline(file, line);
            std::istringstream iss(line);
            std::array<int, D + 1> vertices{};
            for (std::size_t k = 0; k < D + 1; ++k) {
                iss >> vertices[k];
            }
            int ref = 0;
            iss >> ref;

            if (tags.find(ref) != tags.end()) {
                Elt<D> e(node.get());
                for (std::size_t k = 0; k < D + 1; ++k) {
                    e.Set(vertices[k] - 1, k);
                }
                elt.push_back(e);
            }
        }

        std::cout << "nb_node:\t" << NbNode() << "\n";
        std::cout << "nb_elt: \t" << NbElt() << "\n";
    }

    void Print(const std::string& meshfile) const {
        std::cout << "Mesh<" << D << ">.Print(" << meshfile << ")\n";
        std::ofstream file(meshfile);
        file << " MeshVersionFormatted 2\n Dimension\n 3\n Vertices\n " << node->size() << "\n";
        for (const auto& pt : *node) {
            file << " " << pt << "\t 1\n";
        }
        file << " " << GetElementKeyword() << "\n " << elt.size() << "\n";
        for (const auto& e : elt) {
            for (std::size_t k = 0; k < D + 1; ++k) {
                file << " " << e.Index(k) + 1;
            }
            file << " 1\n";
        }
        file << " End\n";
    }

    void PrintNrml(const std::string& meshfile, const std::vector<R3>& vf) const {
        std::cout << "Mesh<" << D << ">.PrintNrml(" << meshfile << ", vector<R3>)\n";
        static_assert(D == 2, "PrintNrml requires a 2D surface mesh");
        std::ofstream file(meshfile);
        file << " MeshVersionFormatted 2\n Dimension\n 3\n Vertices\n " << node->size() << "\n";
        for (const auto& pt : *node) {
            file << " " << pt << "\t 1\n";
        }
        file << " Triangles\n " << elt.size() << "\n";
        for (const auto& e : elt) {
            for (std::size_t k = 0; k < 3; ++k) {
                file << " " << e.Index(k) + 1;
            }
            file << " 1\n";
        }
        file << " Normals\n " << NbElt() << "\n";
        for (const auto& v : vf) {
            file << " " << v << "\n";
        }
        file << " NormalAtTriangleVertices\n " << 3 * NbElt() << "\n";
        for (int j = 1; j <= NbElt(); ++j) {
            for (int i = 1; i <= 3; ++i) {
                file << " " << j << " " << i << " " << j << "\n";
            }
        }
        file << " End\n";
    }

    // Copy input .mesh file and append surface normals for Medit visualization
    void EditNrml(const std::string& meshFileIn,
                  const std::string& meshFileOut,
                  const std::vector<R3>& vf,
                  const std::string& strPos = "End",
                  const std::string& Opt = "") const {
        std::cout << "Mesh<" << D << ">.EditNrml(" << meshFileIn << ", " << meshFileOut << ")\n";
        static_assert(D == 2, "EditNrml requires a 2D surface mesh");
        assert(vf.size() == elt.size());

        std::ifstream infile(meshFileIn);
        std::ofstream outfile(meshFileOut);
        std::string line;

        while (std::getline(infile, line)) {
            if (Trim(line) == strPos) break;
            outfile << line << "\n";
        }

        if (strPos == "Tetrahedra") {
            outfile << " Triangles\n " << elt.size() << "\n";
            for (const auto& e : elt) {
                for (std::size_t k = 0; k < 3; ++k) {
                    outfile << " " << e.Index(k) + 1;
                }
                outfile << " 1\n";
            }
        }

        if (Opt == "Normals") {
            outfile << " Normals\n " << NbElt() << "\n";
            for (const auto& v : vf) {
                outfile << " " << v << "\n";
            }
            outfile << " NormalAtTriangleVertices\n " << 3 * NbElt() << "\n";
            for (std::size_t j = 1; j <= vf.size(); ++j) {
                for (int i = 1; i <= 3; ++i) {
                    outfile << " " << j << " " << i << " " << j << "\n";
                }
            }
        } else if (Opt == "Normal") {
            std::map<int, R3> n;
            for (int m = 0; m < NbElt(); ++m) {
                for (std::size_t p = 0; p < 3; ++p) {
                    n[elt[m].Index(p)] += vf[m];
                }
            }
            for (auto& [idx, vec] : n) {
                double norm = Norm(vec);
                if (norm > 0.0) vec /= norm;
            }

            outfile << " Normals\n " << n.size() << "\n";
            for (const auto& [idx, vec] : n) {
                outfile << " " << vec << "\n";
            }
            outfile << " NormalAtVertices\n " << n.size() << "\n";
            int j = 1;
            for (const auto& [idx, vec] : n) {
                outfile << " " << idx + 1 << " " << j << "\n";
                ++j;
            }
        }

        outfile << "End\n";
    }

    // Export surface mesh and element-wise normals in Gmsh (.msh) format
    void PrintGmshNrm(const std::string& meshfile, const std::vector<R3>& vf) const {
        std::cout << "Mesh<" << D << ">.PrintGmshNrm(" << meshfile << ")\n";
        static_assert(D == 2, "PrintGmshNrm requires a 2D surface mesh");
        std::ofstream file(meshfile);
        file << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
        file << "$PhysicalNames\n1\n2\n1\n$EndPhysicalNames\n";
        file << "$Nodes\n" << node->size() << "\n";
        for (std::size_t j = 0; j < node->size(); ++j) {
            file << j + 1 << " " << (*node)[j] << "\n";
        }
        file << "$EndNodes\n$Elements\n" << elt.size() << "\n";
        for (std::size_t j = 0; j < elt.size(); ++j) {
            file << j + 1 << " 2 1 1";
            for (std::size_t i = 0; i < 3; ++i) {
                file << " " << elt[j].Index(i) + 1;
            }
            file << "\n";
        }
        file << "$EndElements\n$ElementData\n1\n" << '"' << "Normals" << '"' << "\n1\n0.\n3\n0\n3\n" << elt.size() << "\n";
        for (std::size_t n = 0; n < vf.size(); ++n) {
            file << n + 1 << " " << vf[n] << "\n";
        }
        file << "$EndElementData\n";
    }

    [[nodiscard]] Mesh<D - 1> Boundary() const {
        std::cout << "Mesh<" << D << ">.Boundary()\n";
        std::set<Elt<D - 1>> eltb;
        for (const auto& e : elt) {
            for (const auto& f : e.Faces()) {
                auto it = eltb.find(f);
                if (it == eltb.end()) {
                    eltb.insert(f);
                } else {
                    eltb.erase(it);
                }
            }
        }
        Mesh<D - 1> meshb(node, eltb);
        std::cout << "nb_elt: \t" << meshb.NbElt() << "\n";
        return meshb;
    }

    // Extract outward-oriented boundary surface mesh
    [[nodiscard]] Mesh<2> signedBoundary() const {
        std::cout << "Mesh<" << D << ">.signedBoundary()\n";
        static_assert(D == 3, "signedBoundary requires a 3D volume mesh");
        std::set<Elt2D> eltb;
        std::map<Elt2D, int> facexPt;

        for (const auto& e : elt) {
            const auto faces = e.Faces();
            for (std::size_t k = 0; k < 4; ++k) {
                const Elt2D& f = faces[k];
                auto it = facexPt.find(f);
                if (it == facexPt.end()) {
                    facexPt.emplace(f, e.Index(k));
                } else {
                    facexPt.erase(it);
                }
            }
        }

        for (const auto& [face_const, p] : facexPt) {
            Elt2D f = face_const;
            if (Dot(f[0] - (*node)[p], Vprod(f[1] - f[0], f[2] - f[0])) < 0.0) {
                int tmp = f.Index(2);
                f.Set(f.Index(1), 2);
                f.Set(tmp, 1);
            }
            eltb.insert(f);
        }

        Mesh<2> meshb(node, eltb);
        std::cout << "nb_elt: \t" << meshb.NbElt() << "\n";
        return meshb;
    }

    // Export nodal scalar field in Medit (.bb) format
    void Plot(const std::string& filename, const std::vector<double>& f) const {
        std::cout << "Mesh<" << D << ">.Plot(" << filename << ", vector<double>)\n";
        std::ofstream output(filename);
        output << "3\t1\t" << NbNode() << "\t2\n";
        for (std::size_t j = 0; j < f.size(); ++j) {
            output << f[j] << "\t";
            if ((j + 1) % 20 == 0) output << "\n";
        }
        output << "\n";
    }

    void Plot(const std::string& filename, const std::function<double(const R3&)>& fct) const {
        std::vector<double> f(NbNode());
        for (int j = 0; j < NbNode(); ++j) {
            f[j] = fct((*node)[j]);
        }
        Plot(filename, f);
    }
};

using Mesh1D = Mesh<1>;
using Mesh2D = Mesh<2>;
using Mesh3D = Mesh<3>;

#endif // MESH_HPP
