#include "EnergyTetAnisotropicARAP.h"

#include <Eigen/SVD>

#include "../deformable_tools.h"
#include "../../time_integration.h"
#include "../../../utils/include.h"

using namespace stark;
using namespace symx;

EnergyTetAnisotropicARAP::EnergyTetAnisotropicARAP(Stark& stark, spPointDynamics dyn)
	: dyn(dyn)
{
	stark.global_potential->add_potential("EnergyTetAnisotropicARAP", this->conn,
		[&](MappedWorkspace<double>& mws, Element& conn)
		{
			// Unpack connectivity
			std::vector<Index> tet = conn.slice(2, 6);

			// Create symbols
			std::vector<Vector> v1 = mws.make_vectors(this->dyn->v1.data, tet);
			std::vector<Vector> x0 = mws.make_vectors(this->dyn->x0.data, tet);
			Matrix DXinv = mws.make_matrix(this->inv_rest_jacobian, { 3, 3 }, conn["idx"]);
			Vector a = mws.make_vector(this->fiber, conn["idx"]);
			Scalar s = mws.make_scalar(this->fiber_sign, conn["idx"]);
			Scalar rest_volume = mws.make_scalar(this->rest_volume, conn["idx"]);
			Scalar mu_f = mws.make_scalar(this->fiber_stiffness, conn["group"]);
			Scalar dt = mws.make_scalar(stark.dt);

			// Time integration
			std::vector<Vector> x1 = time_integration(x0, v1, dt);

			// Kinematics
			Matrix Dx1 = tet_jacobian(x1);
			Matrix F1 = Dx1 * DXinv;

			// [Kim et al. 2019] Eq. 23 / Dynamic Deformables Eq. 8.31
			Vector Fa = F1 * a;
			Scalar sqrtI5 = sqrt(Fa.squared_norm());
			Scalar energy_density = 0.5 * mu_f * (sqrtI5 - s).powN(2);

			return rest_volume * energy_density;
		}
	);

	stark.callbacks->add_before_time_step([&]() { this->_before_time_step__update_fiber_sign(); });
}

void EnergyTetAnisotropicARAP::_before_time_step__update_fiber_sign()
{
	const int n = (int)this->conn.size();
	#pragma omp parallel for schedule(static)
	for (int c = 0; c < n; c++) {
		const std::array<int32_t, 6>& e = this->conn[c];
		const int idx = e[0];
		const int group = e[1];
		if (!this->inversion_aware[group]) {
			this->fiber_sign[idx] = 1.0;
			continue;
		}

		const Eigen::Vector3d& x0 = this->dyn->x0[e[2]];
		Eigen::Matrix3d Dx;
		Dx.col(0) = this->dyn->x0[e[3]] - x0;
		Dx.col(1) = this->dyn->x0[e[4]] - x0;
		Dx.col(2) = this->dyn->x0[e[5]] - x0;
		const Eigen::Matrix<double, 9, 1>& d = this->inv_rest_jacobian[idx];
		Eigen::Matrix3d DXinv;
		DXinv << d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7], d[8];
		const Eigen::Matrix3d F = Dx * DXinv;

		// Rotation-variant SVD: U, V proper rotations, reflection moved into Sigma
		Eigen::JacobiSVD<Eigen::Matrix3d> svd(F, Eigen::ComputeFullU | Eigen::ComputeFullV);
		Eigen::Matrix3d U = svd.matrixU();
		Eigen::Matrix3d V = svd.matrixV();
		Eigen::Vector3d sigma = svd.singularValues();
		if (U.determinant() < 0.0) { U.col(2) *= -1.0; sigma[2] *= -1.0; }
		if (V.determinant() < 0.0) { V.col(2) *= -1.0; sigma[2] *= -1.0; }

		// I4 = a^T S a with S = V Sigma V^T
		const Eigen::Vector3d Va = V.transpose() * this->fiber[idx];
		const double I4 = Va.dot(sigma.cwiseProduct(Va));
		this->fiber_sign[idx] = (I4 < 0.0) ? -1.0 : 1.0;  // S(0) := 1, Kim et al. patch the singular point
	}
}

EnergyTetAnisotropicARAP::Handler EnergyTetAnisotropicARAP::add(const PointSetHandler& set, const std::vector<std::array<int, 4>>& tets, const std::vector<Eigen::Vector3d>& fibers, const Params& params)
{
	set.exit_if_not_valid("EnergyTetAnisotropicARAP::add");
	if (fibers.size() != tets.size()) {
		std::cout << "Error: EnergyTetAnisotropicARAP::add(): expected one fiber direction per tet (" << tets.size() << "), got " << fibers.size() << std::endl;
		exit(-1);
	}
	const int group = (int)this->fiber_stiffness.size();

	this->scale.push_back(params.scale);
	this->fiber_stiffness.push_back(params.fiber_stiffness);
	this->inversion_aware.push_back(params.inversion_aware);

	for (int tet_i = 0; tet_i < (int)tets.size(); tet_i++) {
		const double fiber_norm = fibers[tet_i].norm();
		if (!(fiber_norm > 1e-12)) {
			std::cout << "Error: EnergyTetAnisotropicARAP::add(): tet " << tet_i << " has a zero or invalid fiber direction" << std::endl;
			exit(-1);
		}

		const std::array<int, 4> conn_glob = set.get_global_indices(tets[tet_i]);
		this->conn.push_back({ (int)this->rest_volume.size(), group, conn_glob[0], conn_glob[1], conn_glob[2], conn_glob[3] });

		Eigen::Matrix3d DX;
		DX.col(0) = params.scale * (this->dyn->X[conn_glob[1]] - this->dyn->X[conn_glob[0]]);
		DX.col(1) = params.scale * (this->dyn->X[conn_glob[2]] - this->dyn->X[conn_glob[0]]);
		DX.col(2) = params.scale * (this->dyn->X[conn_glob[3]] - this->dyn->X[conn_glob[0]]);
		const double volume = DX.determinant() / 6.0;
		if (!(volume > 0.0)) {
			std::cout << "Error: EnergyTetAnisotropicARAP::add(): tet " << tet_i << " has non-positive rest volume" << std::endl;
			exit(-1);
		}
		this->rest_volume.push_back(volume);
		const Eigen::Matrix3d inv = DX.inverse();
		this->inv_rest_jacobian.emplace_back(inv(0, 0), inv(0, 1), inv(0, 2), inv(1, 0), inv(1, 1), inv(1, 2), inv(2, 0), inv(2, 1), inv(2, 2));
		this->fiber.push_back(fibers[tet_i] / fiber_norm);
		this->fiber_sign.push_back(1.0);
	}

	return Handler(this, group);
}

EnergyTetAnisotropicARAP::Params EnergyTetAnisotropicARAP::get_params(const Handler& handler) const
{
	handler.exit_if_not_valid("EnergyTetAnisotropicARAP::get_params");
	const int group = handler.get_idx();

	Params params;
	params.scale = this->scale[group];
	params.fiber_stiffness = this->fiber_stiffness[group];
	params.inversion_aware = this->inversion_aware[group];
	return params;
}

void EnergyTetAnisotropicARAP::set_params(const Handler& handler, const Params& params)
{
	handler.exit_if_not_valid("EnergyTetAnisotropicARAP::set_params");
	const int group = handler.get_idx();
	if (this->scale[group] != params.scale) {
		std::cout << "Error: EnergyTetAnisotropicARAP::set_params(): scale cannot be changed after add()" << std::endl;
		exit(-1);
	}
	this->fiber_stiffness[group] = params.fiber_stiffness;
	this->inversion_aware[group] = params.inversion_aware;
}

int EnergyTetAnisotropicARAP::get_inverted_fiber_count() const
{
	int count = 0;
	for (double s : this->fiber_sign) {
		if (s < 0.0) { count++; }
	}
	return count;
}
