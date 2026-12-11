#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

using HygroThermFEM::Nodes;

TEST(MultiDomain_2D_2, TestExample_1)
{
    SCOPED_TRACE("Begin Test: Simple two elements example with moisture and heat transfer.");

    HygroThermFEM::MultiDomain multiDomain;

    constexpr HygroThermFEM::State state({
        .temperature = 0.0,
        .humidity = 0.0,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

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
    constexpr auto humidity = 0.6;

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

    std::vector<std::vector<double>> correctWaterContentSolution{{1.09823505513, 1.09823505513, 0.00106563329504, 0.00106563329504, 2.06799476541e-06, 2.06799476541e-06},
 {2.13509964206, 2.13509964209, 0.003342184979, 0.00334218497905, 8.88120484795e-06, 8.88120484792e-06},
 {3.10896809379, 3.10896809379, 0.00686290204737, 0.00686290204753, 2.36428280229e-05, 2.36428280227e-05},
 {4.01879411716, 4.01879411721, 0.0116488531532, 0.0116488531534, 5.00267432501e-05, 5.00267432499e-05},
 {4.86393302365, 4.8639330237, 0.0177125207919, 0.0177125207922, 9.21500524082e-05, 9.21500524076e-05},
 {5.65499879828, 5.65499879829, 0.0248422477882, 0.0248422477883, 0.000154000626032, 0.000154000626032},
 {6.40485099471, 6.40485099464, 0.032780768812, 0.0327807688122, 0.000239218339453, 0.000239218339452},
 {7.11301999603, 7.11301999604, 0.0415354697261, 0.0415354697259, 0.000351707795764, 0.000351707795763},
 {7.77935762457, 7.77935762489, 0.0511069648801, 0.0511069648799, 0.000495598406538, 0.000495598406537},
 {8.40400221042, 8.40400221074, 0.0614899694142, 0.0614899694139, 0.000675207266466, 0.000675207266466}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{1.28370042674, 1.28370042674, 0.667705761491, 0.667705761491, 0.499731627855, 0.499731627855},
 {2.11269442743, 2.11269442743, 1.39779458761, 1.39779458761, 1.17187088947, 1.17187088947},
 {2.81250545413, 2.81250545413, 2.10515724983, 2.10515724983, 1.87037492439, 1.87037492439},
 {3.45509057465, 3.45509057465, 2.77834176198, 2.77834176198, 2.5499330324, 2.5499330324},
 {4.05762374865, 4.05762374865, 3.41633628655, 3.41633628655, 3.19838938877, 3.19838938877},
 {4.63088891149, 4.63088891149, 4.02266794877, 4.02266794877, 3.81532581955, 3.81532581955},
 {5.1817913092, 5.1817913092, 4.60206520568, 4.60206520568, 4.40417599356, 4.40417599356},
 {5.70818525307, 5.70818525307, 5.15566275491, 5.15566275491, 4.9666531332, 4.9666531332},
 {6.21010424491, 6.21010424491, 5.68409388927, 5.68409388927, 5.50366236771, 5.50366236771},
 {6.68810921107, 6.68810921107, 6.18798472585, 6.18798472585, 6.01590014468, 6.01590014468}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}

TEST(MultiDomain_2D_2, TestExample_1_Repeat)
{
    SCOPED_TRACE("Begin Test: Repeatability test.");

    HygroThermFEM::MultiDomain multiDomain;

    constexpr HygroThermFEM::State state({
        .temperature = 0.0,
        .humidity = 0.0,
        .pressure = 101325.0,
        .liquidPercent = 1.0
    });

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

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
    constexpr auto humidity = 0.6;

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

    std::vector<std::vector<double>> correctWaterContentSolution{{1.09823505513, 1.09823505513, 0.00106563329504, 0.00106563329504, 2.06799476541e-06, 2.06799476541e-06},
 {2.13509964206, 2.13509964209, 0.003342184979, 0.00334218497905, 8.88120484795e-06, 8.88120484792e-06},
 {3.10896809379, 3.10896809379, 0.00686290204737, 0.00686290204753, 2.36428280229e-05, 2.36428280227e-05},
 {4.01879411716, 4.01879411721, 0.0116488531532, 0.0116488531534, 5.00267432501e-05, 5.00267432499e-05},
 {4.86393302365, 4.8639330237, 0.0177125207919, 0.0177125207922, 9.21500524082e-05, 9.21500524076e-05},
 {5.65499879828, 5.65499879829, 0.0248422477882, 0.0248422477883, 0.000154000626032, 0.000154000626032},
 {6.40485099471, 6.40485099464, 0.032780768812, 0.0327807688122, 0.000239218339453, 0.000239218339452},
 {7.11301999603, 7.11301999604, 0.0415354697261, 0.0415354697259, 0.000351707795764, 0.000351707795763},
 {7.77935762457, 7.77935762489, 0.0511069648801, 0.0511069648799, 0.000495598406538, 0.000495598406537},
 {8.40400221042, 8.40400221074, 0.0614899694142, 0.0614899694139, 0.000675207266466, 0.000675207266466}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{1.28370042674, 1.28370042674, 0.667705761491, 0.667705761491, 0.499731627855, 0.499731627855},
 {2.11269442743, 2.11269442743, 1.39779458761, 1.39779458761, 1.17187088947, 1.17187088947},
 {2.81250545413, 2.81250545413, 2.10515724983, 2.10515724983, 1.87037492439, 1.87037492439},
 {3.45509057465, 3.45509057465, 2.77834176198, 2.77834176198, 2.5499330324, 2.5499330324},
 {4.05762374865, 4.05762374865, 3.41633628655, 3.41633628655, 3.19838938877, 3.19838938877},
 {4.63088891149, 4.63088891149, 4.02266794877, 4.02266794877, 3.81532581955, 3.81532581955},
 {5.1817913092, 5.1817913092, 4.60206520568, 4.60206520568, 4.40417599356, 4.40417599356},
 {5.70818525307, 5.70818525307, 5.15566275491, 5.15566275491, 4.9666531332, 4.9666531332},
 {6.21010424491, 6.21010424491, 5.68409388927, 5.68409388927, 5.50366236771, 5.50366236771},
 {6.68810921107, 6.68810921107, 6.18798472585, 6.18798472585, 6.01590014468, 6.01590014468}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}