#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

using HygroThermFEM::Nodes;
using HygroThermFEM::State;

////////////////////////////////////////////////////////////////////////////////////////////////////
/// This is simple two elements multi-domain example without boundary conditions. Initial
/// temperature and moisture distribution is not same in every node. This case should prove
/// that domain will try to reach equilibrium
////////////////////////////////////////////////////////////////////////////////////////////////////

TEST(MultiDomain_2D_1, TestExample_1)
{
    SCOPED_TRACE("Begin Test: Simple two elements example with moisture and heat transfer.");

    HygroThermFEM::MultiDomain multiDomain;

    // Enter nodes. Arguments are: node number, x-coordinate, y-coordinate

    std::vector<double> gridXCoordinates{0, 0.05, 0.1};

    auto tVal = 0.0;
    auto deltaT = 10.0;
    auto hVal = 0.0;
    auto deltaH = 0.1;
    for(auto val : gridXCoordinates)
    {
        constexpr double initialPressure = 101325.0;
        constexpr double initialMoistureContent = 0.0;
        constexpr double initialTemperature = 20.0;

        multiDomain.nodes().createNode(
          {.x = val,
           .y = 0.00,
           .state = State{
              .temperature = initialTemperature + tVal,
              .humidity = initialMoistureContent + hVal,
              .pressure = initialPressure,
              .liquidPercent = 0
          }});
        multiDomain.nodes().createNode(
          {.x = val,
           .y = 0.05,
           .state = State{
              .temperature = initialTemperature + tVal,
              .humidity = initialMoistureContent + hVal,
              .pressure = initialPressure,
              .liquidPercent = 0
          }});
        tVal += deltaT;
        hVal += deltaH;
    }

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    /// Create elements
    for(size_t i = 1; i <= (multiDomain.nodes().maxIndex() - 2) / 2; ++i)
    {
        const auto node1 = 2u * i + 1u;
        const auto node2 = 2u * i + 2u;
        const auto node3 = 2u * i;
        const auto node4 = 2u * i - 1u;
        multiDomain.createElement({.node1 = node1, .node2 = node2, .node3 = node3, .node4 = node4, .material = material.name()});
    }

    constexpr auto dTime = 360;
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

    std::vector<std::vector<double>> correctWaterContentSolution{{0.00151784561133, 0.00151784561133, 1.06115271865, 1.06115271865, 2.11617671709, 2.11617671709},
 {0.00303929957653, 0.00303929957653, 1.06198475495, 1.06198475495, 2.11299119053, 2.11299119053},
 {0.0045627861345, 0.0045627861345, 1.06259285881, 1.06259285881, 2.11025149625, 2.11025149625},
 {0.00608714244297, 0.00608714244297, 1.06304121233, 1.06304121233, 2.10783043289, 2.10783043289},
 {0.00761151313589, 0.00761151313589, 1.06337366707, 1.06337366707, 2.10564115272, 2.10564115272},
 {0.00913527180989, 0.00913527180989, 1.06362092031, 1.06362092031, 2.10362288757, 2.10362288757},
 {0.0106579620043, 0.0106579620043, 1.06380489031, 1.06380489031, 2.10173225737, 2.10173225737},
 {0.0121792528351, 0.0121792528351, 1.06394147892, 1.06394147892, 2.09993778932, 2.09993778932},
 {0.0136989057807, 0.0136989057807, 1.06404237147, 1.06404237147, 2.09821635127, 2.09821635127},
 {0.0152167499507, 0.0152167499507, 1.06411624258, 1.06411624258, 2.09655076488, 2.09655076488}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{22.2952083366, 22.2952083366, 30.0026684451, 30.0026684451, 37.7095085249, 37.7095085249},
 {24.0648815087, 24.0648815087, 30.0045811545, 30.0045811545, 35.9438787252, 35.9438787252},
 {25.4293478567, 25.4293478567, 30.0060114953, 30.0060114953, 34.5826790757, 34.5826790757},
 {26.4813919064, 26.4813919064, 30.007111743, 30.007111743, 33.5331902439, 33.5331902439},
 {27.2925540184, 27.2925540184, 30.0079724661, 30.0079724661, 32.7239897746, 32.7239897746},
 {27.9179924263, 27.9179924263, 30.008651783, 30.008651783, 32.1000409413, 32.1000409413},
 {28.4002339536, 28.4002339536, 30.0091898902, 30.0091898902, 31.6189235839, 31.6189235839},
 {28.7720665897, 28.7720665897, 30.0096163748, 30.0096163748, 31.2479367461, 31.2479367461},
 {29.0587698834, 29.0587698834, 30.0099539932, 30.0099539932, 30.9618691502, 30.9618691502},
 {29.2798345788, 29.2798345788, 30.010220719, 30.010220719, 30.7412823939, 30.7412823939}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}

TEST(MultiDomain_2D_1, TestExample_1_Repeat)
{
    SCOPED_TRACE("Begin Test: Repeatability test.");

    HygroThermFEM::MultiDomain multiDomain;

    // Enter nodes. Arguments are: node number, x-coordinate, y-coordinate

    std::vector<double> gridXCoordinates{0, 0.05, 0.1};

    constexpr double initialTemperature = 20.0;
    constexpr double initialMoistureContent = 0.0;
    constexpr double initialPressure = 101325.0;

    auto tVal = 0.0;
    auto deltaT = 10.0;
    auto hVal = 0.0;
    auto deltaH = 0.1;
    for(auto val : gridXCoordinates)
    {
        multiDomain.nodes().createNode(
                {.x = val,
                 .y = 0.00,
                 .state = State{
                    .temperature = initialTemperature + tVal,
                    .humidity = initialMoistureContent + hVal,
                    .pressure = initialPressure,
                    .liquidPercent = 0
                }});
        multiDomain.nodes().createNode(
                {.x = val,
                 .y = 0.05,
                 .state = State{
                    .temperature = initialTemperature + tVal,
                    .humidity = initialMoistureContent + hVal,
                    .pressure = initialPressure,
                    .liquidPercent = 0
                }});
        tVal += deltaT;
        hVal += deltaH;
    }

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    /// Create elements
    for(size_t i = 1; i <= (multiDomain.nodes().maxIndex() - 2) / 2; ++i)
    {
        const auto node1 = 2u * i + 1u;
        const auto node2 = 2u * i + 2u;
        const auto node3 = 2u * i;
        const auto node4 = 2u * i - 1u;
        multiDomain.createElement({.node1 = node1, .node2 = node2, .node3 = node3, .node4 = node4, .material = material.name()});
    }

    constexpr auto dTime = 360;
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

    std::vector<std::vector<double>> correctWaterContentSolution{{0.00151784561133, 0.00151784561133, 1.06115271865, 1.06115271865, 2.11617671709, 2.11617671709},
 {0.00303929957653, 0.00303929957653, 1.06198475495, 1.06198475495, 2.11299119053, 2.11299119053},
 {0.0045627861345, 0.0045627861345, 1.06259285881, 1.06259285881, 2.11025149625, 2.11025149625},
 {0.00608714244297, 0.00608714244297, 1.06304121233, 1.06304121233, 2.10783043289, 2.10783043289},
 {0.00761151313589, 0.00761151313589, 1.06337366707, 1.06337366707, 2.10564115272, 2.10564115272},
 {0.00913527180989, 0.00913527180989, 1.06362092031, 1.06362092031, 2.10362288757, 2.10362288757},
 {0.0106579620043, 0.0106579620043, 1.06380489031, 1.06380489031, 2.10173225737, 2.10173225737},
 {0.0121792528351, 0.0121792528351, 1.06394147892, 1.06394147892, 2.09993778932, 2.09993778932},
 {0.0136989057807, 0.0136989057807, 1.06404237147, 1.06404237147, 2.09821635127, 2.09821635127},
 {0.0152167499507, 0.0152167499507, 1.06411624258, 1.06411624258, 2.09655076488, 2.09655076488}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{22.2952083366, 22.2952083366, 30.0026684451, 30.0026684451, 37.7095085249, 37.7095085249},
 {24.0648815087, 24.0648815087, 30.0045811545, 30.0045811545, 35.9438787252, 35.9438787252},
 {25.4293478567, 25.4293478567, 30.0060114953, 30.0060114953, 34.5826790757, 34.5826790757},
 {26.4813919064, 26.4813919064, 30.007111743, 30.007111743, 33.5331902439, 33.5331902439},
 {27.2925540184, 27.2925540184, 30.0079724661, 30.0079724661, 32.7239897746, 32.7239897746},
 {27.9179924263, 27.9179924263, 30.008651783, 30.008651783, 32.1000409413, 32.1000409413},
 {28.4002339536, 28.4002339536, 30.0091898902, 30.0091898902, 31.6189235839, 31.6189235839},
 {28.7720665897, 28.7720665897, 30.0096163748, 30.0096163748, 31.2479367461, 31.2479367461},
 {29.0587698834, 29.0587698834, 30.0099539932, 30.0099539932, 30.9618691502, 30.9618691502},
 {29.2798345788, 29.2798345788, 30.010220719, 30.010220719, 30.7412823939, 30.7412823939}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}