#include <cmath>
#include <stdexcept>
#include <vector>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "EnclosureRadiation.hxx"
#include "TestMaterials.hxx"

using namespace HygroThermFEM;

namespace
{
    //! The facing surfaces of the two bars: one open enclosure, id 0.
    std::vector<EnclosureRadiationSegment> facingSurfaces()
    {
        return {{.node1 = 2, .node2 = 3, .emissivity = 0.9, .enclosureId = 0},
                {.node1 = 8, .node2 = 5, .emissivity = 0.9, .enclosureId = 0}};
    }

    //! Two conducting bars separated by a gap, as in EnclosureRadiation_2D_SteadyState: the
    //! far faces are held at 40 C and 20 C. The enclosure between them is added by the caller.
    void buildBarsWithoutEnclosure(MultiDomain & multiDomain)
    {
        multiDomain.nodes().createNode({.x = 0.0, .y = 0.0});   // 1
        multiDomain.nodes().createNode({.x = 1.0, .y = 0.0});   // 2  bar 1 right face (with 3)
        multiDomain.nodes().createNode({.x = 1.0, .y = 1.0});   // 3
        multiDomain.nodes().createNode({.x = 0.0, .y = 1.0});   // 4
        multiDomain.nodes().createNode({.x = 2.0, .y = 0.0});   // 5  bar 2 left face (with 8)
        multiDomain.nodes().createNode({.x = 3.0, .y = 0.0});   // 6
        multiDomain.nodes().createNode({.x = 3.0, .y = 1.0});   // 7
        multiDomain.nodes().createNode({.x = 2.0, .y = 1.0});   // 8

        const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::TestMaterial());
        multiDomain.createElement({.node1 = 1, .node2 = 2, .node3 = 3, .node4 = 4, .material = material.name()});
        multiDomain.createElement({.node1 = 5, .node2 = 6, .node3 = 7, .node4 = 8, .material = material.name()});

        multiDomain.createBC_FixedTemperature(1, 4, 40.0);
        multiDomain.createBC_FixedTemperature(6, 7, 20.0);
    }

    //! The bars with the facing surfaces forming an open enclosure that radiates to each
    //! other and to an environment held at one temperature. Radiation is the only coupling
    //! between the bars.
    void buildTwoBars(MultiDomain & multiDomain, const double environment = 30.0)
    {
        buildBarsWithoutEnclosure(multiDomain);
        multiDomain.createEnclosureRadiation(facingSurfaces(), {{0u, environment}});
    }

    //! Steady solution of the bars with the environment held at the given temperature.
    std::vector<double> steadyTemperatures(const double environment)
    {
        MultiDomain steadyDomain({.performThermal = true, .performMoisture = false});
        buildTwoBars(steadyDomain, environment);
        const auto steady = steadyDomain.steadyState();
        EXPECT_TRUE(steady.converged);
        return steady.temperature;
    }

    //! Marches the domain over the given timesteps and returns the temperatures reached.
    std::vector<double> marched(MultiDomain & domain,
                                const std::vector<double> & start,
                                const std::size_t firstStep,
                                const std::size_t lastStep)
    {
        constexpr double stepSeconds{1.0e6};
        auto temperatures = start;
        auto humidities = domain.nodes().properties(Variable::humidity);
        for(std::size_t step = firstStep; step < lastStep; ++step)
        {
            const auto solution = domain.transient(temperatures, humidities, stepSeconds, step);
            temperatures = solution.temperature;
            humidities = solution.humidity;
        }
        return temperatures;
    }
}   // namespace

// An enclosure radiates in a transient run as it does in a steady one: marched to rest
// under the same constant conditions, the transient reaches the steady solution.
TEST(EnclosureRadiation_2D_Transient, TwoBarsReachTheSteadySolution)
{
    MultiDomain steadyDomain({.performThermal = true, .performMoisture = false});
    buildTwoBars(steadyDomain);
    const auto steady = steadyDomain.steadyState();
    ASSERT_TRUE(steady.converged);

    MultiDomain transientDomain({.performThermal = true, .performMoisture = false});
    buildTwoBars(transientDomain);
    auto temperatures = transientDomain.nodes().properties(Variable::temperature);
    auto humidities = transientDomain.nodes().properties(Variable::humidity);
    constexpr double stepSeconds{1.0e6};
    constexpr std::size_t steps{400u};
    for(std::size_t step = 0u; step < steps; ++step)
    {
        const auto solution = transientDomain.transient(temperatures, humidities, stepSeconds, step);
        temperatures = solution.temperature;
        humidities = solution.humidity;
    }

    ASSERT_EQ(steady.temperature.size(), temperatures.size());
    for(std::size_t node = 0u; node < temperatures.size(); ++node)
    {
        EXPECT_NEAR(temperatures[node], steady.temperature[node], 1e-3) << "node " << node + 1u;
    }

    // The radiating faces did move: without the enclosure each bar would sit at its own
    // fixed temperature throughout.
    EXPECT_LT(0.5 * (temperatures[1] + temperatures[2]), 39.9);
    EXPECT_GT(0.5 * (temperatures[4] + temperatures[7]), 20.1);
}

// The environment of an open enclosure changes during a transient run.
// Input:  the two bars; environment 30 C for timesteps 0 to 399, then 10 C for 400 to 799
// Output: after the first 400 timesteps the bars sit at the steady solution for 30 C; after
//         the next 400 at the steady solution for 10 C, which is colder on both facing surfaces
TEST(EnclosureRadiation_2D_Transient, TwoBarsFollowTheEnclosureTemperature)
{
    constexpr std::size_t stepsPerStage{400u};
    std::vector<double> environment(stepsPerStage, 30.0);
    environment.insert(environment.end(), stepsPerStage, 10.0);

    MultiDomain transientDomain({.performThermal = true, .performMoisture = false});
    buildBarsWithoutEnclosure(transientDomain);
    transientDomain.createTransientEnclosureRadiation(facingSurfaces(), {{0u, environment}});

    const auto start = transientDomain.nodes().properties(Variable::temperature);
    const auto warm = marched(transientDomain, start, 0u, stepsPerStage);
    const auto cold = marched(transientDomain, warm, stepsPerStage, 2u * stepsPerStage);

    const auto steadyWarm = steadyTemperatures(30.0);
    const auto steadyCold = steadyTemperatures(10.0);
    ASSERT_EQ(steadyWarm.size(), warm.size());
    for(std::size_t node = 0u; node < warm.size(); ++node)
    {
        EXPECT_NEAR(warm[node], steadyWarm[node], 1e-3) << "node " << node + 1u;
        EXPECT_NEAR(cold[node], steadyCold[node], 1e-3) << "node " << node + 1u;
    }

    // The colder environment did cool both facing surfaces.
    EXPECT_LT(0.5 * (cold[1] + cold[2]), 0.5 * (warm[1] + warm[2]) - 0.1);
    EXPECT_LT(0.5 * (cold[4] + cold[7]), 0.5 * (warm[4] + warm[7]) - 0.1);
}

// Input:  two open enclosures with temperature series of different lengths; no open enclosure
// Output: both are refused, since one boundary condition per timestep is created
TEST(EnclosureRadiation_2D_Transient, TemperatureSeriesOfTheEnclosuresMustAgree)
{
    MultiDomain domain({.performThermal = true, .performMoisture = false});
    buildBarsWithoutEnclosure(domain);

    EXPECT_THROW(domain.createTransientEnclosureRadiation(
                   {{.node1 = 2, .node2 = 3, .emissivity = 0.9, .enclosureId = 0},
                    {.node1 = 8, .node2 = 5, .emissivity = 0.9, .enclosureId = 1}},
                   {{0u, {30.0, 20.0}}, {1u, {30.0}}}),
                 std::invalid_argument);
    EXPECT_THROW(domain.createTransientEnclosureRadiation(facingSurfaces(), {}), std::invalid_argument);
}
