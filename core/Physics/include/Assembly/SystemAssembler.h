#pragma once
//
// SystemAssembler.h
// ------------------
// Couche d'assemblage CSR/Triplets. Fusionne l'ancien FlattenedBC.h ici
// (petite struct de donnees, ne justifiait pas son propre fichier).
//
// NOTE DE LAYERING : ce header est volontairement autonome vis-a-vis de
// Core/PhysicsConcepts.h (qui, lui, inclut SystemAssembler.h pour definir
// IElementEquation/IPhysicsDofMapper via ElementContext/FlattenedBC). Le
// type PhysicsState n'est donc que forward-declare ici : SystemAssembler
// ne fait que le transmettre par reference a EquationType::compute_element_matrices,
// jamais y accede directement.

#include <Eigen/Sparse>
#include <Eigen/Core>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <array>

#include "Mesh/include/Mesh.h"
#include "Utils/include/Profiling.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(_MSC_VER)
    #define FORCE_INLINE inline __forceinline
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE inline __attribute__((always_inline))
#else
    #define FORCE_INLINE inline
#endif

struct PhysicsState; // defini dans Core/PhysicsConcepts.h

// --- Conditions aux limites "aplaties", pretes a etre injectees dans le
//     systeme lineaire global par penalisation (voir apply_bcs ci-dessous).
struct FlattenedBC {
    int global_dof;
    double value;
    bool is_dirichlet;
};

// --- Contexte passe a chaque IElementEquation::compute_element_matrices.
struct ElementContext {
    const Element& elem;
    const std::array<std::array<double, 2>, 8>& coords;
    int elem_idx;
    int material_id;
    const Mesh& mesh;
};

class SystemAssembler {
public:
    // Transformation en template pour inlining parfait de l'equation
    template <typename EquationType>
    FORCE_INLINE static void assemble(
        int num_elements, int num_dofs_total, bool is_first_assembly,
        Eigen::SparseMatrix<double>& K_global, Eigen::VectorXd& F_global,
        std::vector<long>& csr_mapping,
        const EquationType& equation, const std::vector<FlattenedBC>& active_bcs,
        const PhysicsState& state,
        const Mesh& mesh,
        bool assemble_matrix = true,
        double* cached_max_diag = nullptr,
        std::vector<long>* diag_csr_indices = nullptr)
    {
        if (is_first_assembly) {
            assemble_initial_triplets(num_elements, num_dofs_total, K_global, F_global,
                                       csr_mapping, equation, active_bcs, state, mesh,
                                       cached_max_diag, diag_csr_indices);
        } else if (assemble_matrix) {
            assemble_fast_csr_bypass(num_elements, num_dofs_total, K_global, F_global,
                                      csr_mapping, equation, active_bcs, state, mesh,
                                      cached_max_diag, diag_csr_indices);
        } else {
            assemble_rhs_only(num_elements, num_dofs_total, F_global,
                              equation, active_bcs, state, mesh,
                              cached_max_diag ? *cached_max_diag : 1.0);
        }
    }

private:
    static constexpr int MAX_LOCAL_DOFS = 16;

    // --- Utilitaires CSR ---
    static long find_csr_index(int row, int col, const int* outer_ptr, const int* inner_ptr) {
        const int* begin = inner_ptr + outer_ptr[col];
        const int* end = inner_ptr + outer_ptr[col + 1];
        const int* it = std::lower_bound(begin, end, row);
        return std::distance(inner_ptr, it);
    }

    static long find_diag_index(int dof, const int* outer_ptr, const int* inner_ptr) {
        return find_csr_index(dof, dof, outer_ptr, inner_ptr);
    }

    // --- Calcul local ---
    template <typename EquationType>
    FORCE_INLINE static void compute_local(int i, const Mesh& mesh, const EquationType& equation,
                               const PhysicsState& state, Eigen::MatrixXd& K_local,
                               Eigen::VectorXd& F_local, std::vector<int>& global_dofs) {
        const Element& elem = mesh.get_elements()[i];
        auto coords = mesh.get_element_coords(i);
        const int material_id = elem.ref_tag;

        ElementContext ctx{elem, coords, i, material_id, mesh};

        K_local.setZero();
        F_local.setZero();
        global_dofs.clear();

        equation.compute_element_matrices(ctx, state, K_local, F_local, global_dofs);
    }

    template <typename EquationType>
    FORCE_INLINE static void compute_local_rhs(int i, const Mesh& mesh, const EquationType& equation,
                               const PhysicsState& state,
                               Eigen::VectorXd& F_local, std::vector<int>& global_dofs) {
        const Element& elem = mesh.get_elements()[i];
        auto coords = mesh.get_element_coords(i);
        const int material_id = elem.ref_tag;

        ElementContext ctx{elem, coords, i, material_id, mesh};

        F_local.setZero();
        global_dofs.clear();

        equation.compute_element_rhs(ctx, state, F_local, global_dofs);
    }

    // --- Application des Conditions aux Limites ---
    static void apply_bcs(double max_diag, const Eigen::VectorXd& diag_global,
                           std::vector<Eigen::Triplet<double>>& triplets, Eigen::VectorXd& F,
                           double* val_ptr, const int* outer_ptr, const int* inner_ptr,
                           const std::vector<FlattenedBC>& active_bcs,
                           const std::vector<long>* diag_csr_indices = nullptr) {
        const double penalty = max_diag * 1e5;
        const bool has_diag_cache = (diag_csr_indices != nullptr && !diag_csr_indices->empty());
        for (const auto& bc : active_bcs) {
            if (bc.is_dirichlet) {
                if (val_ptr == nullptr) triplets.emplace_back(bc.global_dof, bc.global_dof, penalty);
                else {
                    const long d_idx = has_diag_cache ? (*diag_csr_indices)[bc.global_dof]
                                                      : find_diag_index(bc.global_dof, outer_ptr, inner_ptr);
                    val_ptr[d_idx] += penalty;
                }

                F(bc.global_dof) += penalty * bc.value;
            } else if (std::abs(diag_global(bc.global_dof)) < 1e-12) {
                 if (val_ptr == nullptr) triplets.emplace_back(bc.global_dof, bc.global_dof, 1.0);
                 else {
                     const long d_idx = has_diag_cache ? (*diag_csr_indices)[bc.global_dof]
                                                       : find_diag_index(bc.global_dof, outer_ptr, inner_ptr);
                     val_ptr[d_idx] = 1.0;
                 }

                 F(bc.global_dof) = 0.0;
            }
        }
    }

    // --- Algorithme 1 : Assemblage lent (Triplets) ---
    template <typename EquationType>
    static void assemble_initial_triplets(
        int num_elements, int num_dofs_total, Eigen::SparseMatrix<double>& K_global,
        Eigen::VectorXd& F_global, std::vector<long>& csr_mapping,
        const EquationType& equation, const std::vector<FlattenedBC>& active_bcs,
        const PhysicsState& state, const Mesh& mesh,
        double* cached_max_diag = nullptr,
        std::vector<long>* diag_csr_indices = nullptr)
    {
        // Nom et couleur injectes statiquement a la compilation !
        PROFILE_ZONE_NC(EquationType::ZoneAssemblySlow, EquationType::Color);

        int num_threads = 1;
#ifdef _OPENMP
        num_threads = omp_get_max_threads();
#endif
        F_global = Eigen::VectorXd::Zero(num_dofs_total);
        Eigen::VectorXd diag_global = Eigen::VectorXd::Zero(num_dofs_total);

        std::vector<std::vector<Eigen::Triplet<double>>> thread_triplets(num_threads);
        std::vector<Eigen::VectorXd> thread_F(num_threads, Eigen::VectorXd::Zero(num_dofs_total));
        std::vector<Eigen::VectorXd> thread_diag(num_threads, Eigen::VectorXd::Zero(num_dofs_total));

        std::vector<int> element_dofs(num_elements * MAX_LOCAL_DOFS, -1);
        std::vector<int> element_num_dofs(num_elements, 0);

        #pragma omp parallel
        {
#ifdef _OPENMP
            int tid = omp_get_thread_num();
#else
            int tid = 0;
#endif
            thread_triplets[tid].reserve((num_elements / num_threads + 1) * MAX_LOCAL_DOFS * MAX_LOCAL_DOFS);

            Eigen::MatrixXd K_local = Eigen::MatrixXd::Zero(MAX_LOCAL_DOFS, MAX_LOCAL_DOFS);
            Eigen::VectorXd F_local = Eigen::VectorXd::Zero(MAX_LOCAL_DOFS);
            std::vector<int> global_dofs;
            global_dofs.reserve(MAX_LOCAL_DOFS);

            #pragma omp for schedule(static)
            for (int i = 0; i < num_elements; ++i) {
                compute_local(i, mesh, equation, state, K_local, F_local, global_dofs);
                const int n_local = static_cast<int>(global_dofs.size());
                element_num_dofs[i] = n_local;

                for (int a = 0; a < n_local; ++a) {
                    const int gi = global_dofs[a];
                    element_dofs[i * MAX_LOCAL_DOFS + a] = gi;
                    thread_F[tid](gi) += F_local(a);
                    for (int b = 0; b < n_local; ++b) {
                        const int gj = global_dofs[b];
                        thread_triplets[tid].emplace_back(gi, gj, K_local(a, b));
                    }
                    thread_diag[tid](gi) += K_local(a, a);
                }
            }
        }

        // Fusion des threads
        size_t total_triplets = 0;
        for (const auto& v : thread_triplets) total_triplets += v.size();

        std::vector<Eigen::Triplet<double>> all_triplets;
        all_triplets.reserve(total_triplets);
        for (int t = 0; t < num_threads; ++t) {
            all_triplets.insert(all_triplets.end(), thread_triplets[t].begin(), thread_triplets[t].end());
            F_global += thread_F[t];
            diag_global += thread_diag[t];
        }

        const double max_diag = diag_global.size() > 0 ? diag_global.cwiseAbs().maxCoeff() : 1.0;
        if (cached_max_diag) *cached_max_diag = max_diag;
        apply_bcs(max_diag, diag_global, all_triplets, F_global, nullptr, nullptr, nullptr, active_bcs);

        K_global.resize(num_dofs_total, num_dofs_total);
        K_global.setFromTriplets(all_triplets.begin(), all_triplets.end());
        K_global.makeCompressed();

        // === CREATION DU CACHE CSR COMPACT (stride reel max_n_local -> tient en cache L3 !) ===
        int max_n_local = 1;
        for (int i = 0; i < num_elements; ++i) {
            if (element_num_dofs[i] > max_n_local) max_n_local = element_num_dofs[i];
        }
        const size_t stride = static_cast<size_t>(max_n_local);
        const size_t stride2 = stride * stride;
        // Dernier slot stocke la valeur de stride pour assemble_fast_csr_bypass
        csr_mapping.assign(static_cast<size_t>(num_elements) * stride2 + 1, -1);
        csr_mapping.back() = static_cast<long>(stride);
        const int* outer_ptr = K_global.outerIndexPtr();
        const int* inner_ptr = K_global.innerIndexPtr();

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < num_elements; ++i) {
            const int n_local = element_num_dofs[i];
            const int* dofs = &element_dofs[i * MAX_LOCAL_DOFS];
            const size_t base = static_cast<size_t>(i) * stride2;

            for (int a = 0; a < n_local; ++a) {
                for (int b = 0; b < n_local; ++b) {
                    long idx = find_csr_index(dofs[a], dofs[b], outer_ptr, inner_ptr);
                    csr_mapping[base + static_cast<size_t>(a) * stride + static_cast<size_t>(b)] = idx;
                }
            }
        }

        if (diag_csr_indices) {
            diag_csr_indices->resize(num_dofs_total);
            #pragma omp parallel for schedule(static)
            for (int dof = 0; dof < num_dofs_total; ++dof) {
                (*diag_csr_indices)[dof] = find_diag_index(dof, outer_ptr, inner_ptr);
            }
        }
    }

    template <typename EquationType>
    static void assemble_fast_csr_bypass(
        [[maybe_unused]] int num_elements, int num_dofs_total, Eigen::SparseMatrix<double>& K_global,
        Eigen::VectorXd& F_global, const std::vector<long>& csr_mapping,
        const EquationType& equation, const std::vector<FlattenedBC>& active_bcs,
        const PhysicsState& state, const Mesh& mesh,
        double* cached_max_diag = nullptr,
        const std::vector<long>* diag_csr_indices = nullptr)
    {
        // Nom et couleur injectes statiquement a la compilation !
        PROFILE_ZONE_NC(EquationType::ZoneAssemblyFast, EquationType::Color);

        if (F_global.size() != num_dofs_total) {
            F_global.resize(num_dofs_total);
        }
        F_global.setZero();
        double* val_ptr = K_global.valuePtr();
        const int* outer_ptr = K_global.outerIndexPtr();
        const int* inner_ptr = K_global.innerIndexPtr();

        const size_t nnz = static_cast<size_t>(K_global.nonZeros());
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < nnz; ++k) {
            val_ptr[k] = 0.0;
        }

        const size_t stride = (!csr_mapping.empty() && csr_mapping.back() > 0)
            ? static_cast<size_t>(csr_mapping.back())
            : static_cast<size_t>(MAX_LOCAL_DOFS);
        const size_t stride2 = stride * stride;
        const int local_dim = static_cast<int>(stride);

        const auto& color_groups = mesh.get_color_groups();

        #pragma omp parallel
        {
            Eigen::MatrixXd K_local = Eigen::MatrixXd::Zero(local_dim, local_dim);
            Eigen::VectorXd F_local = Eigen::VectorXd::Zero(local_dim);
            std::vector<int> global_dofs;
            global_dofs.reserve(stride);

            for (size_t c = 0; c < color_groups.size(); ++c) {
                const auto& group = color_groups[c];

                #pragma omp for schedule(static)
                for (size_t idx = 0; idx < group.size(); ++idx) {
                    int i = group[idx]; // Indice global de l'element

                    compute_local(i, mesh, equation, state, K_local, F_local, global_dofs);
                    const int n_local = static_cast<int>(global_dofs.size());
                    const size_t base = static_cast<size_t>(i) * stride2;

                    for (int a = 0; a < n_local; ++a) {
                        const int gi = global_dofs[a];
                        F_global(gi) += F_local(a);
                        const long* row_map = &csr_mapping[base + static_cast<size_t>(a) * stride];

                        for (int b = 0; b < n_local; ++b) {
                            val_ptr[row_map[b]] += K_local(a, b);
                        }
                    }
                }
            }
        }

        Eigen::VectorXd diag_global(num_dofs_total);
        double max_diag = 0.0;
        const bool has_diag_cache = (diag_csr_indices != nullptr &&
                                     static_cast<int>(diag_csr_indices->size()) == num_dofs_total);
        #pragma omp parallel for schedule(static) reduction(max:max_diag)
        for (int dof = 0; dof < num_dofs_total; ++dof) {
            const long d_idx = has_diag_cache ? (*diag_csr_indices)[dof]
                                              : find_diag_index(dof, outer_ptr, inner_ptr);
            const double d_val = val_ptr[d_idx];
            diag_global(dof) = d_val;
            const double ad = std::abs(d_val);
            if (ad > max_diag) max_diag = ad;
        }

        if (num_dofs_total == 0) max_diag = 1.0;
        if (cached_max_diag) *cached_max_diag = max_diag;
        std::vector<Eigen::Triplet<double>> unused;
        apply_bcs(max_diag, diag_global, unused, F_global, val_ptr, outer_ptr, inner_ptr,
                  active_bcs, has_diag_cache ? diag_csr_indices : nullptr);
    }

    // --- Algorithme 3 : Assemblage RHS seul (Matrice K inchangee et conservee) ---
    template <typename EquationType>
    static void assemble_rhs_only(
        [[maybe_unused]] int num_elements, int num_dofs_total,
        Eigen::VectorXd& F_global,
        const EquationType& equation, const std::vector<FlattenedBC>& active_bcs,
        const PhysicsState& state, const Mesh& mesh,
        double max_diag)
    {
        PROFILE_ZONE_NC(EquationType::ZoneAssemblyFast, EquationType::Color);

        if (F_global.size() != num_dofs_total) {
            F_global.resize(num_dofs_total);
        }
        F_global.setZero();
        const auto& color_groups = mesh.get_color_groups();

        if (color_groups.empty()) {
            Eigen::VectorXd F_local = Eigen::VectorXd::Zero(MAX_LOCAL_DOFS);
            std::vector<int> global_dofs;
            global_dofs.reserve(MAX_LOCAL_DOFS);
            for (int i = 0; i < num_elements; ++i) {
                compute_local_rhs(i, mesh, equation, state, F_local, global_dofs);
                const int n_local = static_cast<int>(global_dofs.size());
                for (int a = 0; a < n_local; ++a) {
                    F_global(global_dofs[a]) += F_local(a);
                }
            }
        } else {
            #pragma omp parallel
            {
                Eigen::VectorXd F_local = Eigen::VectorXd::Zero(MAX_LOCAL_DOFS);
                std::vector<int> global_dofs;
                global_dofs.reserve(MAX_LOCAL_DOFS);

                for (size_t c = 0; c < color_groups.size(); ++c) {
                    const auto& group = color_groups[c];

                    #pragma omp for schedule(static)
                    for (size_t idx = 0; idx < group.size(); ++idx) {
                        int i = group[idx];

                        compute_local_rhs(i, mesh, equation, state, F_local, global_dofs);
                        const int n_local = static_cast<int>(global_dofs.size());

                        for (int a = 0; a < n_local; ++a) {
                            const int gi = global_dofs[a];
                            F_global(gi) += F_local(a);
                        }
                    }
                }
            }
        }

        const double penalty = max_diag * 1e5;
        for (const auto& bc : active_bcs) {
            if (bc.is_dirichlet) {
                F_global(bc.global_dof) += penalty * bc.value;
            }
        }
    }
};
