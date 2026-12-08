#pragma once
#include "../../../core/Stark.h"
#include "../PointDynamics.h"
#include "../../types.h"

namespace stark
{
	/**
	* @brief Inversion-aware fiber term of [Kim, de Goes, Iben 2019] "Anisotropic Elasticity
	* for Inversion-Safety and Element Rehabilitation" (Anisotropic ARAP).
	*
	*   psi = mu_f / 2 * (sqrt(I5) - sign(I4))^2,   I5 = |F a|^2,   I4 = a^T S a  (F = R S)
	*
	* `a` is the unit fiber direction in the rest configuration (per tet). The term is
	* purely additive: use it on top of an isotropic energy (e.g. EnergyTetStrain / Stable
	* Neo-Hookean) on the same tets.
	*
	* sign(I4) needs a polar decomposition, which is not expressible in symx. It is treated
	* as constant per time step (consistent with dS/dI4 = delta(I4) = 0 almost everywhere)
	* and recomputed before every time step from the positions at time n with a
	* rotation-variant SVD. With inversion_aware = false it is fixed to +1, which gives the
	* "Anisotropic Square Root" model mu_f / 2 * (|F a| - 1)^2.
	*/
	class EnergyTetAnisotropicARAP
	{
	public:
		/* Types */
		struct Params
		{
			STARK_PARAM_SCALE()
			STARK_PARAM_NON_NEGATIVE(double, fiber_stiffness, 1e4)  // mu_f [Pa]
			STARK_PARAM_NO_VALIDATION(bool, inversion_aware, true)
		};
		struct Handler { STARK_COMMON_HANDLER_CONTENTS(EnergyTetAnisotropicARAP, Params) };

	private:
		/* Fields */
		const spPointDynamics dyn;
		symx::LabelledConnectivity<6> conn{ { "idx", "group", "i", "j", "k", "l" } };

		std::vector<double> scale;  // per group
		std::vector<double> fiber_stiffness;  // per group
		std::vector<bool> inversion_aware;  // per group
		std::vector<double> rest_volume;  // per tet
		std::vector<Eigen::Matrix<double, 9, 1>> inv_rest_jacobian;  // per tet
		std::vector<Eigen::Vector3d> fiber;  // per tet, unit length
		std::vector<double> fiber_sign;  // per tet, sign(I4) at the start of the time step

		/* Methods */
		void _before_time_step__update_fiber_sign();

	public:
		/* Methods */
		EnergyTetAnisotropicARAP(Stark& stark, spPointDynamics dyn);
		/**
		* @param fibers Rest fiber direction per tet (normalized internally). Exits on
		*               size mismatch or zero-length directions; leave such tets out instead.
		*/
		Handler add(const PointSetHandler& set, const std::vector<std::array<int, 4>>& tets, const std::vector<Eigen::Vector3d>& fibers, const Params& params);
		Params get_params(const Handler& handler) const;
		void set_params(const Handler& handler, const Params& params);
		/** Number of tets whose fiber was inverted (sign(I4) < 0) at the last update. */
		int get_inverted_fiber_count() const;
	};
}
