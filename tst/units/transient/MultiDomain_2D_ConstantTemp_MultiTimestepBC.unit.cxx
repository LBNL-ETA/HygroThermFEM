#include <algorithm>
#include <cmath>
#include <memory>
#include <ranges>
#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

TEST(MultiDomain_2D_ConstantTemp_MultiTimestepBC, TestExample_1)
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

    // Variable boundary conditions (temperature and humidity) over ten timesteps.
    const std::vector<double> bcTemperatures{20, 19, 18, 17, 16, 15, 16, 17, 18, 19};

    multiDomain.createBC_FixedTemperature(1, 2, bcTemperatures);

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

    std::vector<std::vector<double>> correctWaterContentSolution{{0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0},
                                                                 {0, 0, 0, 0, 0, 0}};

    TestHelper::expectNear(correctWaterContentSolution, waterContentSolution, 1e-6);

    std::vector<std::vector<double>> correctTemperatureSolution{
      {20, 20, 10.395924, 10.395924, 7.7806210, 7.7806210},
      {19, 19, 14.526299, 14.526299, 12.829288, 12.829288},
      {18, 18, 16.110006, 16.110006, 15.284675, 15.284675},
      {17, 17, 16.464697, 16.464697, 16.167839, 16.167839},
      {16, 16, 16.184330, 16.184330, 16.180181, 16.180181},
      {15, 15, 15.568177, 15.568177, 15.722139, 15.722139},
      {16, 16, 15.812770, 15.812770, 15.789970, 15.789970},
      {17, 17, 16.426906, 16.426906, 16.266672, 16.266672},
      {18, 18, 17.223641, 17.223641, 16.982896, 16.982896},
      {19, 19, 18.115504, 18.115504, 17.830574, 17.830574}};

    TestHelper::expectNear(correctTemperatureSolution, temperatureSolution, 1e-6);
}

namespace
{
    void runHourlyTemperatureSeries(const std::size_t nSteps)
    {
        HygroThermFEM::MultiDomain multiDomain;

        const auto & material =
          multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

        constexpr HygroThermFEM::State state({
          .temperature = 20.0,
          .humidity = 0.5,
          .pressure = 101325.0,
          .liquidPercent = 1.0
        });

        TestHelper::SlabBuilder(multiDomain)
          .gridXCoordinates({0.0, 0.05, 0.1})
          .height(0.05)
          .material(material.name())
          .state(state)
          .startCorner(TestHelper::StartCorner::BottomRight)
          .direction(TestHelper::Direction::CounterClockwise)
          .build();

        std::vector<HygroThermFEM::ASHRAEOutsideCoefficients> climate;
        climate.reserve(nSteps);
        for(std::size_t step = 0; step < nSteps; ++step)
        {
            const double seasonalTemperature =
              20.0 + 10.0 * std::sin(2.0 * 3.141592653589793 * (step % 8760) / 8760.0);
            const double seasonalHumidity =
              0.65 + 0.20 * std::sin(2.0 * 3.141592653589793 * (step % 8760) / 8760.0);
            const double windSpeed = 3.0 + 2.0 * ((step % 24) / 24.0);
            climate.push_back({seasonalTemperature, seasonalHumidity, windSpeed});
        }
        multiDomain.createBC_ASHRAEOutsideHc(1, 2, climate);

        auto currentTemperature =
          multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
        std::vector<double> currentHumidity =
          multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);

        for(std::size_t step = 0; step < nSteps; ++step)
        {
            const auto solution =
              multiDomain.transient(currentTemperature, currentHumidity, 3600.0, step);
            EXPECT_TRUE(solution.converged);
            EXPECT_TRUE(std::ranges::all_of(
              solution.temperature, [](double value) { return std::isfinite(value); }));
            EXPECT_TRUE(std::ranges::all_of(
              solution.waterContent, [](double value) { return std::isfinite(value) && value >= 0.0; }));
            EXPECT_LT(solution.temperatureError, 1e-3);
            EXPECT_LT(solution.humidityError, 1e-3);
            currentTemperature = solution.temperature;
            currentHumidity = solution.humidity;
        }
    }
}

TEST(MultiDomain_2D_ConstantTemp_MultiTimestepBC,
     HourlyYearAndMultiYearBoundarySeries)
{
    runHourlyTemperatureSeries(8760);
    runHourlyTemperatureSeries(17520);
}

TEST(MultiDomain_2D_ConstantTemp_MultiTimestepBC,
     BoundarySeriesExhaustionIsExplicit)
{
    HygroThermFEM::MultiDomain multiDomain(
      {.performThermal = true, .performMoisture = false});
    const auto & material =
      multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());
    constexpr HygroThermFEM::State state({
      .temperature = 20.0,
      .humidity = 0.5,
      .pressure = 101325.0,
      .liquidPercent = 1.0
    });
    TestHelper::SlabBuilder(multiDomain)
      .gridXCoordinates({0.0, 0.05, 0.1})
      .height(0.05)
      .material(material.name())
      .state(state)
      .build();

    multiDomain.createBC_FixedTemperature(1, 2, std::vector<double>(8760, 20.0));
    auto temperature =
      multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
    auto humidity =
      multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);

    EXPECT_THROW(
      (void) multiDomain.transient(temperature, humidity, 3600.0, 8760),
      std::runtime_error);
}
