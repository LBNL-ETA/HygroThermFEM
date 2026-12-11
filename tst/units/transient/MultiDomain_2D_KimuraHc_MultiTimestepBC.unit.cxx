#include <memory>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

TEST(MultiDomain_2D_KimuraHc_MultiTimestepBC, TestExample_1)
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

    // Variable boundary conditions (temperature, wind speed and humidity) over ten timesteps.
    const std::vector<HygroThermFEM::KimuraCoefficients> bcCoeff{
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

    multiDomain.createBC_KimuraHc(1, 2, bcCoeff);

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

    std::vector<std::vector<double>> correctWaterContentSolution{{8.54554166853, 8.54554166853, 0.00674957208628, 0.00674957208628, 1.30983893331e-05, 1.30983893331e-05},
 {9.83037018651, 9.83037018653, 0.024190868222, 0.0241908682217, 8.78407802072e-05, 8.78407802075e-05},
 {7.86400551707, 7.86400551708, 0.044248751889, 0.0442487518888, 0.000281081644635, 0.000281081644636},
 {4.77576910473, 4.77576910475, 0.0615442576463, 0.0615442576461, 0.000629215946567, 0.000629215946568},
 {2.54435182388, 2.54435182389, 0.0730594233454, 0.0730594233472, 0.00116104307211, 0.00116104307211},
 {1.58062820945, 1.58062820934, 0.0820077055553, 0.082007705559, 0.00193009414749, 0.00193009414747},
 {1.16601485153, 1.16601485152, 0.0885394562181, 0.0885394562221, 0.00288075433542, 0.0028807543354},
 {0.940804902956, 0.940804902941, 0.0936865283185, 0.0936865283225, 0.00396937584491, 0.00396937584486},
 {0.804858058918, 0.804858058918, 0.0978252733584, 0.0978252733622, 0.00514392055863, 0.00514392055858},
 {0.716947029427, 0.716947029421, 0.101179611106, 0.10117961111, 0.00635088863249, 0.00635088863241}};

    TestHelper::dumpGolden("correctWaterContentSolution", waterContentSolution);
    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{{12.2931649757, 12.2931649757, 6.3861469255, 6.3861469255, 4.77958202119, 4.77958202119},
 {16.3564393311, 16.3564393311, 11.3626212038, 11.3626212038, 9.70653412604, 9.70653412604},
 {19.2202444952, 19.2202444952, 15.2400569862, 15.2400569862, 13.8480459526, 13.8480459526},
 {23.1281129467, 23.1281129467, 19.1687362646, 19.1687362646, 17.8303469107, 17.8303469107},
 {27.3805006669, 27.3805006669, 23.2699699078, 23.2699699078, 21.9017697124, 21.9017697124},
 {28.0804515017, 28.0804515018, 25.5983987468, 25.5983987468, 24.6688528071, 24.6688528071},
 {28.6304264277, 28.6304264277, 27.0583575832, 27.0583575832, 26.4577855071, 26.4577855071},
 {28.5874248236, 28.5874248236, 27.7792577842, 27.7792577842, 27.4474811843, 27.4474811843},
 {28.0066457976, 28.0066457976, 27.8580500536, 27.8580500536, 27.7555026206, 27.7555026206},
 {26.9790419699, 26.9790419699, 27.3911824781, 27.3911824781, 27.4836078816, 27.4836078816}};

    TestHelper::dumpGolden("correctTemperatureSolution", temperatureSolution);
    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}
