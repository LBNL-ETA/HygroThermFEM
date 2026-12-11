#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

TEST(MultiDomain_2D_YazdanianKlemsHc_MultiTimestepBC, TestExample_1)
{
    HygroThermFEM::MultiDomain multiDomain;

    const auto & material = multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

    constexpr HygroThermFEM::State state({
        .temperature = 0.0,
        .humidity = 0.0,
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

    using HygroThermFEM::WindDirection;

    // Variable boundary conditions (temperature, humidity, wind speed and wind direction) over ten timesteps.
    const std::vector<HygroThermFEM::YazdanianKlemsCoefficients> bcCoeff{
      {20.0, 0.6, 3.0, WindDirection::Windward},
      {20.0, 0.5, 3.0, WindDirection::Windward},
      {20.0, 0.4, 3.0, WindDirection::Windward},
      {20.0, 0.3, 4.0, WindDirection::Windward},
      {20.0, 0.2, 4.2, WindDirection::Windward},
      {18.0, 0.2, 4.6, WindDirection::Leeward},
      {16.0, 0.2, 5.0, WindDirection::Leeward},
      {14.0, 0.2, 5.3, WindDirection::Leeward},
      {12.0, 0.2, 5.5, WindDirection::Leeward},
      {10.0, 0.2, 5.9, WindDirection::Leeward}};

    multiDomain.createBC_YazdanianKlemsHc(1, 2, bcCoeff);

    constexpr auto dTime = 3600;
    constexpr auto nSteps = 10;

    auto temperatures = multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
    auto humidities = multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);
    std::vector<std::vector<double>> temperatureSolution;
    std::vector<std::vector<double>> waterContentSolution;
    size_t timestepIndex{0u};

    for(auto i = 0; i < nSteps; ++i)
    {
        auto aSolution = multiDomain.transient(temperatures, humidities, dTime, timestepIndex);
        temperatureSolution.push_back(aSolution.temperature);
        waterContentSolution.push_back(aSolution.waterContent);
        temperatures = aSolution.temperature;
        humidities = aSolution.humidity;
        ++timestepIndex;
    }

    std::vector<std::vector<double>> correctWaterContentSolution{{5.93978669664, 5.93978669667, 0.00546130534469, 0.00546130534463, 1.059834649e-05, 1.05983464901e-05},
 {8.77184550418, 8.77184550419, 0.0164375613452, 0.0164375613451, 5.15353417109e-05, 5.1535341711e-05},
 {9.55364045172, 9.55364045172, 0.0298545145172, 0.0298545145172, 0.000141540144629, 0.000141540144629},
 {8.81134622644, 8.81134622631, 0.0435909192187, 0.043590919219, 0.000290789799358, 0.000290789799358},
 {6.83590032314, 6.83590032299, 0.0561738153695, 0.0561738153699, 0.000502624814274, 0.000502624814273},
 {5.26698497187, 5.26698497176, 0.0673671122677, 0.0673671122681, 0.000773486977281, 0.000773486977279},
 {4.17024924301, 4.17024924301, 0.0762123965939, 0.0762123965934, 0.00109084487639, 0.00109084487638},
 {3.38238705358, 3.38238705366, 0.0833778307896, 0.0833778307883, 0.00144591162371, 0.00144591162371},
 {2.81540444915, 2.81540444936, 0.0892440281144, 0.0892440281115, 0.00182931452661, 0.00182931452662},
 {2.39499961296, 2.39499961317, 0.094069664611, 0.0940696646069, 0.00223113725457, 0.00223113725458}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{6.51789565958, 6.51789565958, 3.38816150961, 3.38816150961, 2.53580265293, 2.53580265293},
 {8.7130372742, 8.7130372742, 6.04739628652, 6.04739628652, 5.16399198913, 5.16399198913},
 {9.7459916369, 9.7459916369, 7.85992267153, 7.85992267153, 7.18173342191, 7.18173342191},
 {10.7217952251, 10.7217952251, 9.26569409307, 9.26569409307, 8.74148528516, 8.74148528516},
 {11.223662235, 11.223662235, 10.2221234815, 10.2221234815, 9.84972520081, 9.84972520081},
 {11.3550010576, 11.3550010576, 10.7693182899, 10.7693182899, 10.5380957372, 10.5380957372},
 {11.5273137238, 11.5273137238, 11.1388618799, 11.1388618799, 10.9878735209, 10.9878735209},
 {11.5031775203, 11.5031775202, 11.31332603, 11.31332603, 11.2316209122, 11.2316209122},
 {11.2578507532, 11.2578507532, 11.2779021008, 11.2779021008, 11.266446282, 11.266446282},
 {10.7938576469, 10.7938576468, 11.0282882426, 11.0282882426, 11.0884020151, 11.0884020151}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}
