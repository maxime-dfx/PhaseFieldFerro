#pragma once
#include "Mesh/include/Mesh.h"
#include "Mesh/include/FEM/ReferenceElement.h"
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

#if defined(_MSC_VER)
    #define FORCE_INLINE inline __forceinline
#elif defined(__GNUC__) || defined(__clang__)
    #define FORCE_INLINE inline __attribute__((always_inline))
#else
    #define FORCE_INLINE inline
#endif

class ElementIntegrator {
private:
    // Implémentation templatisée inlinée à 100% par le compilateur
    template<typename RefElem, typename NBuf, typename GradNBuf, typename Func>
    FORCE_INLINE static void integrate_impl(const std::array<std::array<double, 2>, 8>& coords,
                                            NBuf& N_buffer,
                                            GradNBuf& grad_N_buffer,
                                            Func&& compute_physics)
    {
        constexpr int n_nodes = RefElem::get_num_nodes();
        const auto& precomputed = RefElem::get_precomputed_gauss_points();

        for (const auto& p_gp : precomputed) {
            const auto& gp = p_gp.gp;
            const auto& N_local = p_gp.N;
            const auto& dN_xi_local = p_gp.dN_xi;
            const auto& dN_eta_local = p_gp.dN_eta;

            double dx_dxi = 0.0, dy_dxi = 0.0, dx_deta = 0.0, dy_deta = 0.0;
            for (int i = 0; i < n_nodes; ++i) {
                dx_dxi  += dN_xi_local[i] * coords[i][0];
                dy_dxi  += dN_xi_local[i] * coords[i][1];
                dx_deta += dN_eta_local[i] * coords[i][0];
                dy_deta += dN_eta_local[i] * coords[i][1];
            }
            double detJ = (dx_dxi * dy_deta) - (dx_deta * dy_dxi);

            if (std::isfinite(detJ) && std::abs(detJ) > 1e-12) {
                double dV = gp.weight * std::abs(detJ) * RefElem::get_weight_multiplier();
                double inv_detJ = 1.0 / detJ;

                for (int i = 0; i < n_nodes; ++i) {
                    N_buffer(i) = N_local[i];
                    grad_N_buffer(0, i) = ( dy_deta * dN_xi_local[i] - dy_dxi * dN_eta_local[i]) * inv_detJ;
                    grad_N_buffer(1, i) = (-dx_deta * dN_xi_local[i] + dx_dxi * dN_eta_local[i]) * inv_detJ;
                }

                compute_physics(n_nodes, dV, gp);
            }
        }
    }

public:
    template<typename NBuf, typename GradNBuf, typename Func>
    FORCE_INLINE static void integrate(const Element& elem,
                                       const std::array<std::array<double, 2>, 8>& coords,
                                       NBuf& N_buffer,
                                       GradNBuf& grad_N_buffer,
                                       Func&& compute_physics)
    {
        switch (elem.get_num_nodes()) {
            case 3:
                integrate_impl<ElementT3>(coords, N_buffer, grad_N_buffer, std::forward<Func>(compute_physics));
                break;
            case 4:
                integrate_impl<ElementQ4>(coords, N_buffer, grad_N_buffer, std::forward<Func>(compute_physics));
                break;
            case 6:
                integrate_impl<ElementT6>(coords, N_buffer, grad_N_buffer, std::forward<Func>(compute_physics));
                break;
            case 8:
                integrate_impl<ElementQ8>(coords, N_buffer, grad_N_buffer, std::forward<Func>(compute_physics));
                break;
            default:
                throw std::runtime_error("Nombre de noeuds non supporte pour l'integration : " + std::to_string(elem.get_num_nodes()));
        }
    }
};
