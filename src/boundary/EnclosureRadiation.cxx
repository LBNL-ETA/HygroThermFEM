#include "EnclosureRadiation.hxx"

#include <cmath>
#include <set>
#include <stdexcept>

#include <WCEViewer.hpp>

#include "Common.hxx"
#include "Nodes.hxx"


namespace HygroThermFEM
{
    namespace
    {
        constexpr double zeroCelsiusInKelvin = 273.15;

        //! Inverse of the radiosity system matrix (I - (1 - eps) F).
        std::vector<std::vector<double>> radiosityInverse(const std::vector<std::vector<double>> & viewFactors,
                                                          const std::vector<double> & emissivity)
        {
            const auto count{viewFactors.size()};
            std::vector<std::vector<double>> systemData(count, std::vector<double>(count, 0.0));
            for(std::size_t row = 0; row < count; ++row)
            {
                const double oneMinusEmissivity = 1.0 - emissivity[row];
                for(std::size_t col = 0; col < count; ++col)
                {
                    const double identity = (row == col) ? 1.0 : 0.0;
                    systemData[row][col] = identity - oneMinusEmissivity * viewFactors[row][col];
                }
            }
            const FenestrationCommon::SquareMatrix system{systemData};
            return system.inverse().getMatrix();
        }

        std::vector<double> multiply(const std::vector<std::vector<double>> & matrix,
                                     const std::vector<double> & vector)
        {
            std::vector<double> result(matrix.size(), 0.0);
            for(std::size_t row = 0; row < matrix.size(); ++row)
            {
                for(std::size_t col = 0; col < vector.size(); ++col)
                {
                    result[row] += matrix[row][col] * vector[col];
                }
            }
            return result;
        }

        //! One temperature per enclosure as a series of a single value.
        std::map<std::size_t, std::vector<double>>
          heldForTheWholeRun(const std::map<std::size_t, double> & openEnclosureTemperatures)
        {
            std::map<std::size_t, std::vector<double>> result;
            for(const auto & [enclosureId, temperature] : openEnclosureTemperatures)
            {
                result[enclosureId] = {temperature};
            }
            return result;
        }

        //! The series in Kelvin. An empty series gives no temperature to radiate to.
        std::map<std::size_t, std::vector<double>>
          toKelvin(const std::map<std::size_t, std::vector<double>> & temperaturesPerTimestep)
        {
            std::map<std::size_t, std::vector<double>> result;
            for(const auto & [enclosureId, series] : temperaturesPerTimestep)
            {
                if(series.empty())
                {
                    throw std::invalid_argument(
                      "An open radiation enclosure needs at least one environment temperature.");
                }
                auto & kelvin{result[enclosureId]};
                kelvin.reserve(series.size());
                for(const double temperature : series)
                {
                    kelvin.push_back(celsiusToKelvin(temperature));
                }
            }
            return result;
        }
    }

    EnclosureRadiation::EnclosureRadiation(Nodes & nodePool,
                                           std::vector<EnclosureRadiationSegment> segments,
                                           std::map<std::size_t, double> openEnclosureTemperatures,
                                           const bool smoothViewFactors,
                                           const EnclosureSurfaceTemperature surfaceTemperature) :
        EnclosureRadiation(PerTimestep{},
                           nodePool,
                           std::move(segments),
                           heldForTheWholeRun(openEnclosureTemperatures),
                           smoothViewFactors,
                           surfaceTemperature)
    {}

    EnclosureRadiation EnclosureRadiation::withTemperaturePerTimestep(
      Nodes & nodePool,
      std::vector<EnclosureRadiationSegment> segments,
      const std::map<std::size_t, std::vector<double>> & openEnclosureTemperaturesPerTimestep,
      const bool smoothViewFactors,
      const EnclosureSurfaceTemperature surfaceTemperature)
    {
        return EnclosureRadiation{PerTimestep{},
                                  nodePool,
                                  std::move(segments),
                                  openEnclosureTemperaturesPerTimestep,
                                  smoothViewFactors,
                                  surfaceTemperature};
    }

    EnclosureRadiation::EnclosureRadiation(
      PerTimestep /*perTimestep*/,
      Nodes & nodePool,
      std::vector<EnclosureRadiationSegment> segments,
      const std::map<std::size_t, std::vector<double>> & openEnclosureTemperaturesPerTimestep,
      const bool smoothViewFactors,
      const EnclosureSurfaceTemperature surfaceTemperature) :
        m_Nodes(nodePool),
        m_Segments(std::move(segments)),
        m_SurfaceTemperature(surfaceTemperature),
        m_EnvironmentKelvin(toKelvin(openEnclosureTemperaturesPerTimestep))
    {
        const auto count = m_Segments.size();

        std::set<std::size_t> openIds;
        for(const auto & [enclosureId, series] : m_EnvironmentKelvin)
        {
            openIds.insert(enclosureId);
        }

        // View factors from the WCE engine, built from the segment node coordinates (geometry is
        // fixed for the whole solve).
        std::vector<Viewer::RadiationSegment> radiationSegments;
        radiationSegments.reserve(count);
        for(const auto & segment : m_Segments)
        {
            if(segment.kind == EnclosureSurfaceKind::FixedTemperature)
            {
                // Non-meshed enclosure surface (e.g. an IGU gap end-face): use the supplied
                // coordinates; its nodes are not in the FEM pool.
                radiationSegments.push_back({.startPoint = {segment.startX, segment.startY},
                                             .endPoint = {segment.endX, segment.endY},
                                             .emissivity = segment.emissivity,
                                             .enclosureId = segment.enclosureId});
            }
            else
            {
                const auto & node1 = m_Nodes.getNode(segment.node1);
                const auto & node2 = m_Nodes.getNode(segment.node2);
                radiationSegments.push_back({.startPoint = {node1.X(), node1.Y()},
                                             .endPoint = {node2.X(), node2.Y()},
                                             .emissivity = segment.emissivity,
                                             .enclosureId = segment.enclosureId});
            }
        }

        const Viewer::ViewFactorOptions options{.leastSquaresSmoothing = smoothViewFactors,
                                                .openEnclosureIds = openIds};
        const auto viewFactors = Viewer::computeEnclosureViewFactors(radiationSegments, {}, options);
        m_ViewFactors = viewFactors.viewFactors.getMatrix();
        m_EnvironmentViewFactor = viewFactors.environmentViewFactor;

        m_Emissivity.reserve(count);
        m_IsOpen.reserve(count);
        for(std::size_t idx = 0; idx < count; ++idx)
        {
            m_Emissivity.push_back(m_Segments[idx].emissivity);
            m_IsOpen.push_back(openIds.contains(m_Segments[idx].enclosureId));
        }
        m_RadiosityInverse = radiosityInverse(m_ViewFactors, m_Emissivity);
    }

    std::size_t EnclosureRadiation::numberOfSegments() const
    {
        return m_Segments.size();
    }

    std::vector<double> EnclosureRadiation::currentSegmentTemperatures() const
    {
        std::vector<double> result;
        result.reserve(m_Segments.size());
        for(const auto & segment : m_Segments)
        {
            if(segment.kind == EnclosureSurfaceKind::FixedTemperature)
            {
                // Non-meshed surface held at its (computed) fixed temperature, e.g. the IGU gap
                // end-faces at the hole/cavity temperature.
                result.push_back(segment.fixedTemperature);
                continue;
            }
            const auto temperature1 =
              m_Nodes.getNode(segment.node1).property(Variable::temperature);
            const auto temperature2 =
              m_Nodes.getNode(segment.node2).property(Variable::temperature);
            if(m_SurfaceTemperature == EnclosureSurfaceTemperature::SegmentIsothermal)
            {
                // Conrad's convention (bcrad2): the segment radiates at the fourth-power mean of
                // its node temperatures, ts = (0.5 (T1^4 + T2^4))^(1/4), evaluated in Kelvin.
                const auto kelvin1{celsiusToKelvin(temperature1)};
                const auto kelvin2{celsiusToKelvin(temperature2)};
                const auto meanKelvin{
                  std::pow(0.5 * (std::pow(kelvin1, 4) + std::pow(kelvin2, 4)), 0.25)};
                result.push_back(meanKelvin - zeroCelsiusInKelvin);
            }
            else
            {
                result.push_back(0.5 * (temperature1 + temperature2));
            }
        }
        return result;
    }

    double EnclosureRadiation::environmentKelvin(const std::size_t segmentIndex,
                                                 const std::size_t timestepIndex) const
    {
        const auto & series{m_EnvironmentKelvin.at(m_Segments[segmentIndex].enclosureId)};
        if(series.size() == 1u)
        {
            return series.front();
        }
        if(timestepIndex >= series.size())
        {
            throw std::out_of_range("The radiation enclosure has fewer environment temperatures "
                                    "than the number of timesteps requested.");
        }
        return series[timestepIndex];
    }

    void EnclosureRadiation::solveIfNeeded(const std::size_t timestepIndex)
    {
        // The environment temperature belongs to the timestep, so a result solved for another
        // timestep is stale even when no surface temperature has moved.
        const auto temperatures = currentSegmentTemperatures();
        if(m_Solved && timestepIndex == m_CachedTimestep && temperatures == m_CachedTemperatures)
        {
            return;
        }

        const auto count = m_Segments.size();
        const double sigma = Constants::STEFANBOLTZMANN;

        // Blackbody emissive power of each surface and of each open enclosure's environment.
        std::vector<double> emissivePower(count, 0.0);
        std::vector<double> environmentEmissivePower(count, 0.0);
        for(std::size_t idx = 0; idx < count; ++idx)
        {
            const double surfaceKelvin = celsiusToKelvin(temperatures[idx]);
            emissivePower[idx] = sigma * std::pow(surfaceKelvin, 4);
            if(m_IsOpen[idx])
            {
                environmentEmissivePower[idx] =
                  sigma * std::pow(environmentKelvin(idx, timestepIndex), 4);
            }
        }

        // Radiosity system  (I - (1 - eps) F) J = eps Eb + (1 - eps) Fenv Eb_env.
        std::vector<double> rightHandSide(count, 0.0);
        for(std::size_t row = 0; row < count; ++row)
        {
            const double oneMinusEmissivity = 1.0 - m_Emissivity[row];
            rightHandSide[row] = m_Emissivity[row] * emissivePower[row]
                                 + oneMinusEmissivity * m_EnvironmentViewFactor[row]
                                     * environmentEmissivePower[row];
        }

        const auto radiosity = multiply(m_RadiosityInverse, rightHandSide);

        // Irradiation G_i and the effective radiant temperature T_rad,i = (G_i / sigma)^(1/4).
        m_RadiantTemperature.assign(count, 0.0);
        for(std::size_t row = 0; row < count; ++row)
        {
            double irradiation = m_EnvironmentViewFactor[row] * environmentEmissivePower[row];
            for(std::size_t col = 0; col < count; ++col)
            {
                irradiation += m_ViewFactors[row][col] * radiosity[col];
            }
            const double radiantKelvin = std::pow(std::max(irradiation, 0.0) / sigma, 0.25);
            m_RadiantTemperature[row] = radiantKelvin - zeroCelsiusInKelvin;
        }

        m_CachedTemperatures = temperatures;
        m_CachedTimestep = timestepIndex;
        m_Solved = true;
    }

    double EnclosureRadiation::effectiveRadiantTemperature(const std::size_t segmentIndex,
                                                           const std::size_t timestepIndex)
    {
        solveIfNeeded(timestepIndex);
        return m_RadiantTemperature[segmentIndex];
    }

    EnclosureSurfaceTemperature EnclosureRadiation::surfaceTemperatureModel() const
    {
        return m_SurfaceTemperature;
    }

    double EnclosureRadiation::segmentSurfaceTemperature(const std::size_t segmentIndex,
                                                         const std::size_t timestepIndex)
    {
        solveIfNeeded(timestepIndex);
        return m_CachedTemperatures[segmentIndex];
    }
}   // namespace HygroThermFEM
