#include <algorithm>

#include "BoundaryCondition2D.hxx"
#include "Nodes.hxx"
#include "Materials.hxx"
#include "VectorOperators.hxx"
#include "Common.hxx"
#include "ConvectiveCoefficient.hxx"

namespace HygroThermFEM
{
    ////////////////////////////////////////////////////////
    /// IConvectiveBCBase
    ////////////////////////////////////////////////////////

    IConvectiveBCBase::IConvectiveBCBase(Nodes & nodePool,
                                         const size_t index1,
                                         const size_t index2,
                                         const double airTemperature,
                                         const double airHumidity,
                                         std::unique_ptr<IConvectiveCoefficient> convectiveCoeffCalc) :
        IBCLinear2D(nodePool, index1, index2),
        m_AirTemperature(airTemperature),
        m_AirHumidity(airHumidity),
        m_ConvectiveCoeffCalc(std::move(convectiveCoeffCalc))
    {}

    ////////////////////////////////////////////////////////
    /// IConvectionBC
    ////////////////////////////////////////////////////////

    IConvectionBC::IConvectionBC(Nodes & nodePool,
                                 const size_t index1,
                                 const size_t index2,
                                 const double airTemperature,
                                 std::unique_ptr<IConvectiveCoefficient> convectiveCoeffCalc,
                                 const double airHumidity,
                                 const bool simulateMoisture) :
        IConvectiveBCBase(nodePool, index1, index2, airTemperature, airHumidity, std::move(convectiveCoeffCalc)),
        m_SimulateVaporFluxEnergy(simulateMoisture)
    {}

    BCVector IConvectionBC::R_Vector() const
    {
        auto rightHandSide = m_ConvectiveCoeffCalc->convectiveCoefficients() * m_AirTemperature;

        // Moisture is dumping some energy into domain. However, it is possible that user
        // choose not to simulate moisture in which case energy should not be included in
        // simulation. The flag arrives collapsed with the domain's heat-of-evaporation
        // physics option (ThermalDomain::vaporFluxEnergyOn) at BC creation.
        if(m_SimulateVaporFluxEnergy)
        {
            // Vapor leaking part is added here
            // The surface exchanges vapour on the difference of vapour PRESSURES, the same
            // potential as the diffusion inside the material. The transfer coefficient is
            // the Lewis value for a content difference, so the pressure difference is
            // turned into a content difference at the air temperature.
            const double contentPerPressure{vaporContentPerPressureAtTemperature(m_AirTemperature)};
            BCVector vaporLeak{};
            for(std::size_t j = 0; j < numOfBCNodes; ++j)
            {
                const double nodeTemperature = m_Nodes[j].property(Variable::temperature);
                const double humidity = m_Nodes[j].property(Variable::humidity);
                vaporLeak[j] = (m_AirHumidity * vaporPressureAtTemperature(m_AirTemperature)
                                - humidity * vaporPressureAtTemperature(nodeTemperature))
                               * contentPerPressure * heatOfEvaporation(nodeTemperature);
            }
            const auto vaporFluxEnergy =
              vaporLeak * m_ConvectiveCoeffCalc->waterVaporTransferCoefficient();
            rightHandSide = rightHandSide + vaporFluxEnergy;
        }

        return m_PsiVector * rightHandSide;
    }

    BCMatrix2D IConvectionBC::H_Matrix() const
    {
        return m_PsiPsiMatrix.mmultColumns(m_ConvectiveCoeffCalc->convectiveCoefficients());
    }

    /////////////////////////////////////////////////////
    /// IMoistureBC
    /////////////////////////////////////////////////////

    IMoistureBC::IMoistureBC(Nodes & nodePool,
                             Materials & materialPool,
                             const size_t index1,
                             const size_t index2,
                             const std::string & materialName,
                             const double airHumidity,
                             const double airTemperature,
                             std::unique_ptr<IConvectiveCoefficient> convectiveCoeffCalc) :
        IConvectiveBCBase(nodePool, index1, index2, airTemperature, airHumidity, std::move(convectiveCoeffCalc)),
        m_Material(materialPool.material(materialName))
    {}

    BCVector IMoistureBC::R_Vector() const
    {
        const auto satOutside = saturationConcentrationAtTemperature(m_AirTemperature);
        const auto gconv =
          m_ConvectiveCoeffCalc->waterVaporTransferCoefficient() * satOutside * m_AirHumidity;
        return m_PsiVector * gconv;
    }

    BCMatrix2D IMoistureBC::H_Matrix() const
    {
        // Surface side of beta (p_air - p_surface) / (R_v T_air): the saturation pressure
        // at the node, turned into a content at the AIR temperature like the air side.
        const double contentPerPressure{vaporContentPerPressureAtTemperature(m_AirTemperature)};
        BCVector concentration{};
        for(std::size_t j = 0; j < numOfBCNodes; ++j)
        {
            const double nodeTemperature = m_Nodes[j].property(Variable::temperature);
            concentration[j] = vaporPressureAtTemperature(nodeTemperature) * contentPerPressure;
        }
        const auto vaporFlux =
          concentration * m_ConvectiveCoeffCalc->waterVaporTransferCoefficient();

        return m_PsiPsiMatrix.mmultColumns(vaporFlux);
    }

}   // namespace HygroThermFEM
