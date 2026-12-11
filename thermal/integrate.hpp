#pragma once
#include "evidence/exposure.hpp"

namespace thermal {
struct Run {
    std::size_t completed = 0;
    std::size_t steps = 0;
    Field field;
    std::vector<StageEvidence> history;
};

struct SampleRequest {
    double time = 0;
    std::size_t cell = 0;
};

// A constant-position leg of a moving probe: the recorder samples `cell`
// throughout [from, to].
struct TrajectoryLeg {
    double from = 0;
    double to = 0;
    std::size_t cell = 0;
};

struct LegTrace {
    TrajectoryLeg leg;
    Exposure evidence;
    double start_temperature = 0;
    double end_temperature = 0;
    bool initialized = false;
};

class Integrator {
public:
    explicit Integrator(const Config& config);
    Run begin() const;
    void advance(Run& run, std::size_t target) const;
    void validate_run(const Run& run) const;
    // Replay stages [0, through) and evaluate cell temperatures at arbitrary
    // instants by linear interpolation between accepted step endpoints.
    std::vector<double> sample_points(std::size_t through,
        const std::vector<SampleRequest>& requests) const;
    // Accumulate threshold exposure for a piecewise-constant moving trajectory,
    // splitting solver steps at leg boundaries.
    std::vector<LegTrace> trace_legs(std::size_t through,
        const std::vector<TrajectoryLeg>& legs, double threshold) const;
private:
    const Config& config_;
    HeatOperator op_;
    std::size_t count_steps(std::size_t ordinal, const BoundaryOperator& rhs,
        std::size_t remaining) const;
    StageEvidence run_stage(Field& field, std::size_t ordinal, const BoundaryOperator& rhs,
        std::size_t count) const;
};
}
