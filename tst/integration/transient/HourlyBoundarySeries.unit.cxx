#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <numbers>
#include <ranges>
#include <vector>

#include <gtest/gtest.h>

#include "HygroThermFEM2D.hxx"
#include "SlabCreator.hxx"
#include "TestHelpers.hxx"
#include "TestMaterials.hxx"

/////////////////////////////////////////////////////////////////////////////////////
/// Years of hourly boundary series on a small block.
///
/// Each run steps hour by hour through a boundary series with one entry per step, 8760
/// to a year, and keeps only the current solution in hand. The block is 0.1 m of Cottaer
/// sandstone in two elements, so that the runs measure the stepping and not the mesh.
/// What is asserted has a known answer without any reference data: a climate that
/// repeats every year leaves the block in the same state at the end of each year, and a
/// block that is sealed for moisture keeps its water.
/////////////////////////////////////////////////////////////////////////////////////

namespace
{
    constexpr std::size_t hoursPerYear{8760u};
    constexpr std::size_t hoursPerDay{24u};
    constexpr double hourSeconds{3600.0};

    //! Position of an hourly step within its year, as an angle.
    double yearAngle(const std::size_t step)
    {
        return 2.0 * std::numbers::pi * static_cast<double>(step % hoursPerYear)
               / static_cast<double>(hoursPerYear);
    }

    //! Position of an hourly step within its day, as an angle.
    double dayAngle(const std::size_t step)
    {
        return 2.0 * std::numbers::pi * static_cast<double>(step % hoursPerDay)
               / static_cast<double>(hoursPerDay);
    }

    //! Outside air of an hourly step: a seasonal wave in temperature and humidity and a
    //! daily ramp in wind speed. It repeats exactly every 8760 steps.
    HygroThermFEM::ASHRAEOutsideCoefficients climateAt(const std::size_t step)
    {
        const double season{std::sin(yearAngle(step))};
        const double windSpeed{3.0
                               + 2.0 * static_cast<double>(step % hoursPerDay)
                                   / static_cast<double>(hoursPerDay)};
        return {20.0 + 10.0 * season, 0.65 + 0.20 * season, windSpeed};
    }

    //! Face temperature of an hourly step: a seasonal wave with a daily one on top.
    double faceTemperatureAt(const std::size_t step)
    {
        return 20.0 + 10.0 * std::sin(yearAngle(step)) + 5.0 * std::sin(dayAngle(step));
    }

    //! One entry per hourly step.
    template<typename Entry>
    std::vector<Entry> hourlySeries(const std::size_t nSteps, Entry (*entryAt)(std::size_t))
    {
        std::vector<Entry> series;
        series.reserve(nSteps);
        std::ranges::transform(std::views::iota(std::size_t{0u}, nSteps),
                               std::back_inserter(series),
                               entryAt);
        return series;
    }

    //! 0.1 m of Cottaer sandstone in two elements. Nodes 1 and 2 are the face that the
    //! boundary conditions below act on; every other face is sealed.
    void buildBlock(HygroThermFEM::MultiDomain & multiDomain, const double humidity)
    {
        const auto & material =
          multiDomain.materials().createSolidMaterial(TestHelper::CottaerSandstone());

        const HygroThermFEM::State state({.temperature = 20.0,
                                          .humidity = humidity,
                                          .pressure = 101325.0,
                                          .liquidPercent = 1.0});

        TestHelper::SlabBuilder(multiDomain)
          .gridXCoordinates({0.0, 0.05, 0.1})
          .height(0.05)
          .material(material.name())
          .state(state)
          .startCorner(TestHelper::StartCorner::BottomRight)
          .direction(TestHelper::Direction::CounterClockwise)
          .build();
    }

    //! Water held by the block per metre of depth [kg/m]: each of the two elements holds
    //! its mean nodal water content times its area.
    double storedWater(const std::vector<double> & water)
    {
        constexpr double elementArea{0.05 * 0.05};
        const double faceElement{0.25 * (water[0] + water[1] + water[2] + water[3])};
        const double farElement{0.25 * (water[2] + water[3] + water[4] + water[5])};
        return elementArea * (faceElement + farElement);
    }

    bool isPhysical(const HygroThermFEM::Solution & solution)
    {
        return std::ranges::all_of(solution.temperature,
                                   [](const double value) { return std::isfinite(value); })
               && std::ranges::all_of(solution.waterContent, [](const double value) {
                      return std::isfinite(value) && value >= 0.0;
                  });
    }

    //! What an hourly run leaves behind for the tests to judge.
    struct HourlyRun
    {
        std::vector<HygroThermFEM::Solution> yearEnds;
        std::vector<double> storedWaterPerStep;
        double worstTemperatureError{0.0};
        double worstHumidityError{0.0};
        bool physical{true};
    };

    //! Steps the block hour by hour, keeping only the current solution in hand.
    HourlyRun steppedHourly(HygroThermFEM::MultiDomain & multiDomain, const std::size_t nSteps)
    {
        auto temperature = multiDomain.nodes().properties(HygroThermFEM::Variable::temperature);
        auto humidity = multiDomain.nodes().properties(HygroThermFEM::Variable::humidity);
        HourlyRun run;
        for(std::size_t step = 0u; step < nSteps; ++step)
        {
            const auto solution = multiDomain.transient(temperature, humidity, hourSeconds, step);
            run.physical = run.physical && isPhysical(solution);
            run.worstTemperatureError = (std::max)(run.worstTemperatureError, solution.temperatureError);
            run.worstHumidityError = (std::max)(run.worstHumidityError, solution.humidityError);
            run.storedWaterPerStep.push_back(storedWater(solution.waterContent));
            if((step + 1u) % hoursPerYear == 0u)
            {
                run.yearEnds.push_back(solution);
            }
            temperature = solution.temperature;
            humidity = solution.humidity;
        }
        return run;
    }

    void expectSoundRun(const HourlyRun & run)
    {
        EXPECT_TRUE(run.physical) << "a temperature or water content left the physical range";
        EXPECT_LT(run.worstTemperatureError, 1e-3);
        EXPECT_LT(run.worstHumidityError, 1e-3);
    }
}   // namespace

//! Three years of hourly outside air on one face of the block, 26280 steps, each reading
//! its own entry of the boundary series (2.4 s measured in a release build).
//! Input:  a climate that repeats exactly every 8760 steps
//! Output: every step is sound, and the block ends its third year in the state in which it
//!         ended its second: a repeating climate leaves no drift from year to year
TEST(HourlyBoundarySeries, ARepeatingClimateEndsEveryYearInTheSameState)
{
    constexpr std::size_t years{3u};
    constexpr std::size_t nSteps{years * hoursPerYear};

    HygroThermFEM::MultiDomain multiDomain;
    buildBlock(multiDomain, 0.5);
    multiDomain.createBC_ASHRAEOutsideHc(1, 2, hourlySeries(nSteps, climateAt));

    const auto run{steppedHourly(multiDomain, nSteps)};

    expectSoundRun(run);
    ASSERT_EQ(run.yearEnds.size(), years);
    // Measured between the ends of years two and three: 2e-10 K and 1.6e-9 in humidity.
    // The first year still carries the start, 1.1e-5 in humidity away from the second.
    TestHelper::expectNear(run.yearEnds[1].temperature, run.yearEnds[2].temperature, 1e-8);
    TestHelper::expectNear(run.yearEnds[1].humidity, run.yearEnds[2].humidity, 1e-8);
}

//! A year of hourly temperature swings on one face of the block, with no face open to
//! moisture.
//! Input:  face temperature between 5 and 35 C, 8760 steps; humidity 0.8 at the start
//! Output: every step is sound, and the water held by the block stays what it was: it
//!         moves within the block as the temperature does, and none enters or leaves
TEST(HourlyBoundarySeries, ASealedBlockKeepsItsWaterOverAYear)
{
    HygroThermFEM::MultiDomain multiDomain;
    buildBlock(multiDomain, 0.8);
    const double initialWater{
      storedWater(multiDomain.nodes().properties(HygroThermFEM::Variable::water))};
    multiDomain.createBC_FixedTemperature(1, 2, hourlySeries(hoursPerYear, faceTemperatureAt));

    const auto run{steppedHourly(multiDomain, hoursPerYear)};

    expectSoundRun(run);
    const double worstDrift{
      std::ranges::max(run.storedWaterPerStep | std::views::transform([&](const double water) {
                           return std::abs(water - initialWater) / initialWater;
                       }))};
    // Pinned at twice the measured 2.93e-7. The drift does not build up with the step
    // count: 9.7e-8 after two steps, unchanged to step 1000, 2.93e-7 from mid-year to the
    // end. It is the level SealedStrip_Conservation pins over 240 steps (1.05e-7).
    EXPECT_LT(worstDrift, 6e-7) << "relative change of the water held by the sealed block";
}
