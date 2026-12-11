#include "thermal/integrate.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace thermal {
namespace {
bool close(double a, double b) {
    return std::abs(a - b) <= 1e-9 * std::max({1.0, std::abs(a), std::abs(b)});
}

class Stepper {
public:
    Stepper(const HeatOperator& op, const BoundaryOperator& rhs, std::size_t count)
        : op_(op), rhs_(rhs), u1_(count), u2_(count), slope_(count), next_(count) {}

    void step(Field& field, double dt, HeatRates& integrated) {
        const auto a = op_.evaluate(rhs_, field, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u1_[i] = field[i] + dt * slope_[i];
        }
        const auto b = op_.evaluate(rhs_, u1_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u2_[i] = 0.75 * field[i] + 0.25 * (u1_[i] + dt * slope_[i]);
        }
        const auto c = op_.evaluate(rhs_, u2_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            next_[i] = field[i] + (2.0 / 3.0) * (u2_[i] + dt * slope_[i] - field[i]);
            if (!std::isfinite(next_[i]) || std::abs(next_[i]) > 1e16) {
                throw std::runtime_error("temperature advance left the model bounds");
            }
        }
        integrate_heat(integrated, a, b, c, dt);
        field.swap(next_);
    }
    const Field& prior() const { return next_; }
private:
    const HeatOperator& op_;
    const BoundaryOperator& rhs_;
    Field u1_, u2_, slope_, next_;
};
}

Integrator::Integrator(const Config& config) : config_(config), op_(config) {}

Run Integrator::begin() const { return {0, 0, op_.initial(), {}}; }

std::size_t Integrator::count_steps(std::size_t ordinal, const BoundaryOperator& rhs,
    std::size_t remaining) const {
    const double duration = config_.stages[ordinal].end - config_.start(ordinal);
    const double bound = std::min(config_.max_step, rhs.stable_step);
    const double needed = std::ceil(duration / bound);
    if (!std::isfinite(needed) || needed < 1 || needed > static_cast<double>(remaining)) {
        throw std::runtime_error("step budget would be exceeded in stage: " + config_.stages[ordinal].name);
    }
    return static_cast<std::size_t>(needed);
}

StageEvidence Integrator::run_stage(Field& field, std::size_t ordinal, const BoundaryOperator& boundary,
    std::size_t count) const {
    StageEvidence ledger;
    ledger.ordinal = ordinal;
    ledger.steps = count;
    ledger.from = config_.start(ordinal);
    ledger.to = config_.stages[ordinal].end;
    ledger.energy_start = op_.energy(field);
    ledger.smallest_step = std::numeric_limits<double>::infinity();
    std::vector<std::size_t> indices;
    for (const auto& probe : config_.probes) {
        const auto index = config_.cell(probe.x, probe.y);
        indices.push_back(index);
        ledger.probes.push_back(initial_exposure(field[index], probe.threshold, ledger.from));
    }
    Stepper method(op_, boundary, field.size());
    double time = ledger.from;
    const double nominal = (ledger.to - ledger.from) / static_cast<double>(count);
    for (std::size_t i = 1; i <= count; ++i) {
        const double next = i == count ? ledger.to : ledger.from + nominal * static_cast<double>(i);
        const double dt = next - time;
        if (dt <= 0 || dt > boundary.stable_step * (1 + 1e-9)) {
            throw std::runtime_error("time step cannot be represented safely");
        }
        ledger.smallest_step = std::min(ledger.smallest_step, dt);
        ledger.largest_step = std::max(ledger.largest_step, dt);
        method.step(field, dt, ledger.integrated);
        for (std::size_t j = 0; j < indices.size(); ++j) {
            const auto index = indices[j];
            observe(ledger.probes[j], method.prior()[index], field[index],
                config_.probes[j].threshold, time, next);
        }
        time = next;
    }
    for (const auto index : indices) ledger.probe_final.push_back(field[index]);
    ledger.energy_end = op_.energy(field);
    validate_stage_evidence(config_, ledger, ordinal);
    const double scale = std::max({1.0, std::abs(ledger.energy_start), std::abs(ledger.energy_end),
        std::abs(ledger.integrated.total())});
    if (std::abs(balance_residual(ledger)) > 1e-8 * scale) {
        throw std::runtime_error("discrete energy balance outside tolerance");
    }
    return ledger;
}

void Integrator::advance(Run& run, std::size_t target) const {
    validate_run(run);
    if (target < run.completed || target > config_.stages.size()) {
        throw std::runtime_error("target is outside the remaining handoff stages");
    }
    while (run.completed < target) {
        auto boundary = op_.prepare(config_.stages[run.completed]);
        const auto count = count_steps(run.completed, boundary, config_.step_budget - run.steps);
        Field candidate = run.field;
        auto evidence = run_stage(candidate, run.completed, boundary, count);
        run.history.push_back(std::move(evidence));
        run.field.swap(candidate);
        ++run.completed;
        run.steps += count;
    }
}

void Integrator::validate_run(const Run& run) const {
    if (run.completed > config_.stages.size() || run.completed != run.history.size() ||
        run.field.size() != op_.initial().size() || run.steps > config_.step_budget) {
        throw std::runtime_error("invalid checkpoint dimensions or progress");
    }
    if (!std::all_of(run.field.begin(), run.field.end(), [](double t) {
        return std::isfinite(t) && std::abs(t) <= 1e16;
    })) throw std::runtime_error("checkpoint contains invalid temperature");
    std::size_t steps = 0;
    double energy = op_.energy(op_.initial());
    for (std::size_t i = 0; i < run.completed; ++i) {
        const auto& stage = run.history[i];
        validate_stage_evidence(config_, stage, i);
        if (!close(stage.energy_start, energy) || stage.steps > config_.step_budget - steps) {
            throw std::runtime_error("checkpoint history has a gap");
        }
        steps += stage.steps;
        energy = stage.energy_end;
    }
    if (steps != run.steps || !close(energy, op_.energy(run.field))) {
        throw std::runtime_error("checkpoint field conflicts with energy ledger");
    }
    for (std::size_t i = 0; i < config_.probes.size(); ++i) {
        const auto& p = config_.probes[i];
        const auto index = config_.cell(p.x, p.y);
        const double expected = run.completed ? run.history.back().probe_final[i] : op_.initial()[index];
        if (expected != run.field[index]) throw std::runtime_error("checkpoint conflicts with probe ledger");
    }
    if (!run.completed && run.field != op_.initial()) throw std::runtime_error("initial field mismatch");
}

namespace {
double time_epsilon(double time) {
    return 1e-10 * std::max(1.0, std::abs(time));
}
double clamp_fraction(double value) {
    return std::max(0.0, std::min(1.0, value));
}
}

std::vector<double> Integrator::sample_points(std::size_t through,
    const std::vector<SampleRequest>& requests) const {
    if (through > config_.stages.size()) {
        throw std::runtime_error("sample replay target is outside the scenario");
    }
    const std::size_t cells = op_.initial().size();
    for (const auto& request : requests) {
        if (!std::isfinite(request.time) || request.time < 0 || request.cell >= cells) {
            throw std::runtime_error("invalid exact-time sample request");
        }
    }
    std::vector<std::size_t> order(requests.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (requests[a].time != requests[b].time) return requests[a].time < requests[b].time;
        return a < b;
    });
    // Each instant belongs to the earliest stage whose end reaches it; a
    // stage-boundary instant is sampled at the end of the earlier stage.
    std::vector<std::size_t> owner(requests.size(), static_cast<std::size_t>(-1));
    for (std::size_t i = 0; i < requests.size(); ++i) {
        for (std::size_t s = 0; s < through; ++s) {
            if (requests[i].time <= config_.stages[s].end + time_epsilon(config_.stages[s].end)) {
                owner[i] = s;
                break;
            }
        }
        if (owner[i] == static_cast<std::size_t>(-1)) {
            throw std::runtime_error("sample time lies outside the completed handoff prefix");
        }
    }
    std::vector<double> values(requests.size(), 0.0);
    Field field = op_.initial();
    for (std::size_t s = 0; s < through; ++s) {
        const double from = config_.start(s);
        const double to = config_.stages[s].end;
        std::vector<std::size_t> owned;
        for (std::size_t index : order) {
            if (owner[index] == s) owned.push_back(index);
        }
        auto boundary = op_.prepare(config_.stages[s]);
        const auto count = count_steps(s, boundary, config_.step_budget);
        Stepper method(op_, boundary, cells);
        HeatRates unused_heat;
        const double nominal = (to - from) / static_cast<double>(count);
        double time = from;
        std::size_t cursor = 0;
        const auto consume = [&](double endpoint) {
            while (cursor < owned.size()) {
                const auto& request = requests[owned[cursor]];
                if (request.time > endpoint + time_epsilon(endpoint)) break;
                double fraction = clamp_fraction((request.time - time) / (endpoint - time));
                const double previous = method.prior()[request.cell];
                values[owned[cursor]] = previous + fraction * (field[request.cell] - previous);
                ++cursor;
            }
        };
        // Instants at the stage start read the carried field directly.
        while (cursor < owned.size() &&
               requests[owned[cursor]].time <= from + time_epsilon(from)) {
            const auto& request = requests[owned[cursor]];
            values[owned[cursor]] = field[request.cell];
            ++cursor;
        }
        for (std::size_t i = 1; i <= count; ++i) {
            const double next = i == count ? to : from + nominal * static_cast<double>(i);
            const double dt = next - time;
            method.step(field, dt, unused_heat);
            consume(next);
            time = next;
        }
        while (cursor < owned.size()) {
            values[owned[cursor]] = field[requests[owned[cursor]].cell];
            ++cursor;
        }
    }
    return values;
}

std::vector<LegTrace> Integrator::trace_legs(std::size_t through,
    const std::vector<TrajectoryLeg>& legs, double threshold) const {
    if (through > config_.stages.size() || !std::isfinite(threshold)) {
        throw std::runtime_error("invalid trajectory trace request");
    }
    const std::size_t cells = op_.initial().size();
    for (const auto& leg : legs) {
        if (!std::isfinite(leg.from) || !std::isfinite(leg.to) || leg.to <= leg.from ||
            leg.cell >= cells) {
            throw std::runtime_error("invalid trajectory leg");
        }
    }
    std::vector<LegTrace> traces(legs.size());
    Field field = op_.initial();
    for (std::size_t s = 0; s < through; ++s) {
        const double from = config_.start(s);
        const double to = config_.stages[s].end;
        auto boundary = op_.prepare(config_.stages[s]);
        const auto count = count_steps(s, boundary, config_.step_budget);
        Stepper method(op_, boundary, cells);
        HeatRates unused_heat;
        const double nominal = (to - from) / static_cast<double>(count);
        double time = from;
        for (std::size_t i = 1; i <= count; ++i) {
            const double next = i == count ? to : from + nominal * static_cast<double>(i);
            const double dt = next - time;
            method.step(field, dt, unused_heat);
            for (std::size_t k = 0; k < legs.size(); ++k) {
                const auto& leg = legs[k];
                const double u = std::max(time, leg.from);
                const double v = std::min(next, leg.to);
                if (!(v > u + time_epsilon(u))) continue;
                const auto temperature_at = [&](double when) {
                    const double fraction = clamp_fraction((when - time) / dt);
                    const double previous = method.prior()[leg.cell];
                    return previous + fraction * (field[leg.cell] - previous);
                };
                const double tu = temperature_at(u);
                const double tv = temperature_at(v);
                auto& trace = traces[k];
                if (!trace.initialized) {
                    trace.leg = leg;
                    trace.evidence = initial_exposure(tu, threshold, u);
                    trace.start_temperature = tu;
                    trace.initialized = true;
                }
                observe(trace.evidence, tu, tv, threshold, u, v);
                trace.end_temperature = tv;
            }
            time = next;
        }
    }
    for (std::size_t k = 0; k < legs.size(); ++k) {
        if (!traces[k].initialized) {
            throw std::runtime_error("trajectory leg never overlaps the replayed prefix");
        }
    }
    return traces;
}
}
