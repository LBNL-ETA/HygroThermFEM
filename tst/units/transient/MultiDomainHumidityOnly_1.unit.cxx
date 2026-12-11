#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

using HygroThermFEM::Nodes;

//////////////////////////////////////////////////////////////////////////////////////////////////
// Test case with multi domain where only humidity calculations are performed while temperature is
// kept identical
//////////////////////////////////////////////////////////////////////////////////////////////////

TEST(MultiDomainHumidityOnly_1, TestExample_1)
{
    SCOPED_TRACE("Begin Test: Simple two elements example with moisture and heat transfer.");

    HygroThermFEM::MultiDomain multiDomain({.performThermal = false, .performMoisture = true});

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    constexpr HygroThermFEM::State state({
        .temperature = 0.0,
        .humidity = 0.6,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    TestHelper::SlabBuilder(multiDomain)
        .gridXCoordinates({0, 0.05, 0.1})
        .height(0.05)
        .material(material.name())
        .state(state)
        .startCorner(TestHelper::StartCorner::BottomRight)
        .direction(TestHelper::Direction::CounterClockwise)
        .build();

    /// Create Boundary Conditions
    constexpr auto hc = 1.0;
    constexpr auto airTemperature = 20.0;
    constexpr auto humidity = 0.0;

    const HygroThermFEM::FixedBCHCCoefficients bcCoeff{airTemperature, hc, humidity};

    multiDomain.createBC_FixedHc(1, 2, bcCoeff);

    constexpr auto dTime = 3600;
    constexpr auto nSteps = 10;

    auto temperatures = multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
    auto humidities = multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);
    std::vector<std::vector<double>> temperatureSolution;
    std::vector<std::vector<double>> waterContentSolution;

    for(auto i = 0; i < nSteps; ++i)
    {
        auto aSolution = multiDomain.transient(temperatures, humidities, dTime);
        temperatureSolution.push_back(aSolution.temperature);
        waterContentSolution.push_back(aSolution.waterContent);
        temperatures = aSolution.temperature;
        humidities = aSolution.humidity;
    }

    std::vector<std::vector<double>> correctWaterContentSolution{{7.07284474801, 7.07284474797, 7.36652026501, 7.36652026501, 7.36666652077, 7.36666652077},
 {6.78627059611, 6.78627059597, 7.36623122745, 7.36623122745, 7.36666608699, 7.36666608699},
 {6.50676527989, 6.50676527976, 7.36580322134, 7.36580322128, 7.36666522711, 7.36666522711},
 {6.23415428806, 6.23415428793, 7.36523982207, 7.36523982204, 7.36666380665, 7.36666380665},
 {5.96826741908, 5.96826741901, 7.36454451589, 7.36454451591, 7.36666169471, 7.36666169471},
 {5.70893867417, 5.70893867404, 7.36372070243, 7.36372070237, 7.36665876391, 7.36665876391},
 {5.45600615372, 5.4560061536, 7.36277169652, 7.36277169649, 7.36665489032, 7.36665489032},
 {5.21138776192, 5.21138776179, 7.36165983828, 7.36165983826, 7.36664991259, 7.36664991259},
 {4.97826379616, 4.97826379607, 7.36032264014, 7.36032264024, 7.36664360726, 7.36664360726},
 {4.75609381086, 4.75609381075, 7.35877096785, 7.35877096794, 7.36663576192, 7.36663576192}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0},
 {0, 0, 0, 0, 0, 0}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}
