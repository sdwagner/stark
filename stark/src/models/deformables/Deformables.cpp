#include "Deformables.h"

#include "../../utils/include.h"

using namespace stark;

Deformables::Deformables(Stark& stark, spPointDynamics dyn)
	: point_sets(dyn)
{
	this->output = std::make_shared<DeformablesMeshOutput>(stark, dyn);
	this->lumped_inertia = std::make_shared<EnergyLumpedInertia>(stark, dyn);
	this->prescribed_positions = std::make_shared<EnergyPrescribedPositions>(stark, dyn);
	this->tet_prescribed_positions = std::make_shared<EnergyPrescribedPositionsTetBarycentric>(stark, dyn);
	this->segment_strain = std::make_shared<EnergySegmentStrain>(stark, dyn);
	this->triangle_strain = std::make_shared<EnergyTriangleStrain>(stark, dyn);
	this->triangle_orthotropic_stvk = std::make_shared<EnergyTriangleOrthotropicStVK>(stark, dyn);
	this->epidermis = std::make_shared<EnergyEpidermis>(stark, dyn);
	this->triangle_stretching = std::make_shared<EnergyTriangleStretching>(stark, dyn);
	this->discrete_shells = std::make_shared<EnergyDiscreteShells>(stark, dyn);
	this->triangle_quadratic_bending = std::make_shared<EnergyQuadraticBending>(stark, dyn);
	this->tet_strain = std::make_shared<EnergyTetStrain>(stark, dyn);
	this->tet_anisotropic_arap = std::make_shared<EnergyTetAnisotropicARAP>(stark, dyn);
	this->triangle_area = std::make_shared<EnergyTriangleArea>(stark, dyn);
}
