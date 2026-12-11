#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

TEST(MultiDomain_2D_ASHRAEInsideHc_MultiTimestepBC, TestExample_1)
{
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

    // Variable boundary conditions (temperature, pressure and humidity) over ten timesteps.
    const std::vector<HygroThermFEM::ASHRAEInsideCoefficients> bcCoeff{{20.0, 0.6, 101325.0},
                                                                       {20.0, 0.5, 101325.0},
                                                                       {20.0, 0.4, 101325.0},
                                                                       {20.0, 0.3, 101325.0},
                                                                       {20.0, 0.2, 101325.0},
                                                                       {18.0, 0.2, 101325.0},
                                                                       {16.0, 0.2, 101325.0},
                                                                       {14.0, 0.2, 101325.0},
                                                                       {12.0, 0.2, 101325.0},
                                                                       {10.0, 0.2, 101325.0}};

    constexpr auto surfaceTilt{90.0};    // degrees
    constexpr auto surfaceHeight{1.0};   // meters

    multiDomain.createBC_ASHRAEInsideHc(1, 2, bcCoeff, surfaceHeight, surfaceTilt);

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

    std::vector<std::vector<double>> correctWaterContentSolution{{3.09585158505, 3.09585158505, 0.00300394943337, 0.00300394943337, 5.82953979831e-06, 5.82953979831e-06},
 {5.00544573721, 5.00544573721, 0.00929625925777, 0.00929625925777, 2.64987385714e-05, 2.64987385714e-05},
 {6.0804365864, 6.08043658626, 0.0172891193394, 0.0172891193396, 6.97577282886e-05, 6.97577282885e-05},
 {6.47829017363, 6.47829017335, 0.026136938508, 0.0261369385082, 0.000141384589303, 0.000141384589302},
 {6.29945213604, 6.29945213573, 0.0352474944008, 0.0352474944012, 0.000244806409067, 0.000244806409066},
 {6.00112663307, 6.00112663283, 0.044385536471, 0.0443855364713, 0.000381700102006, 0.000381700102005},
 {5.63052367562, 5.63052367543, 0.053369458152, 0.0533694581524, 0.000552097999191, 0.000552097999189},
 {5.23145331763, 5.23145331744, 0.0620212528629, 0.0620212528635, 0.000754527050643, 0.000754527050641},
 {4.85866315152, 4.85866315149, 0.070040396495, 0.0700403964966, 0.000985828640317, 0.000985828640313},
 {4.53170232747, 4.53170232734, 0.0774624385494, 0.0774624385511, 0.00124263469253, 0.00124263469252}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{3.53711909412, 3.53711909412, 1.8393760807, 1.8393760807, 1.37664543398, 1.37664543398},
 {5.06722166782, 5.06722166782, 3.45892279462, 3.45892279462, 2.93508908165, 2.93508908165},
 {6.02233361813, 6.02233361814, 4.72625075456, 4.72625075456, 4.27566063983, 4.27566063983},
 {6.69106006568, 6.69106006569, 5.69286283734, 5.69286283734, 5.33636122608, 5.33636122608},
 {7.1547491869, 7.15474918691, 6.41090548248, 6.41090548248, 6.14062063466, 6.14062063466},
 {7.44869128955, 7.44869128956, 6.92011384497, 6.92011384497, 6.72407098898, 6.72407098898},
 {7.60403625873, 7.60403625874, 7.25525031924, 7.25525031924, 7.12169241323, 7.12169241323},
 {7.6489900771, 7.64899007711, 7.44770250787, 7.44770250787, 7.3657752916, 7.3657752916},
 {7.61789771665, 7.61789771665, 7.53044202002, 7.53044202002, 7.48911878534, 7.48911878534},
 {7.5255959283, 7.52559592831, 7.52721717437, 7.52721717437, 7.51774786273, 7.51774786273}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}
