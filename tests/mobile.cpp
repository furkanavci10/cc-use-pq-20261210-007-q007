#include "tests/check.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "evidence/mobile.hpp"
#include "evidence/survey.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <unistd.h>
#include <vector>

using namespace thermal;
namespace {
bool near_double(double a, double b, double bound) {
    return std::isfinite(a) && std::abs(a - b) <= bound;
}
#ifndef THERMAL_FIXTURE_DIR
#define THERMAL_FIXTURE_DIR "."
#endif
const std::string fixtureDir = THERMAL_FIXTURE_DIR;
const std::string mobileScene = fixtureDir + "/mobile/boxchange.therm";
const std::string mobileRecordPath = fixtureDir + "/mobile/boxchange.mobile";
const std::string mobileLocationsPath = fixtureDir + "/mobile/boxchange.locations";
const std::string fixedSurveyPath = fixtureDir + "/mobile/boxchange-ref.survey";

struct Scratch {
    std::filesystem::path path;
    Scratch() {
        auto pattern = (std::filesystem::temp_directory_path() / "thermal-mobile-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) throw std::runtime_error("cannot create private mobile scratch");
        path = created;
    }
    ~Scratch() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};

double peak_hypothesis_error(const MobileComparison& comparison) {
    double peak = 0;
    for (const auto& row : comparison.rows) {
        for (const auto& hypothesis : row.hypotheses) {
            peak = std::max(peak, std::abs(hypothesis.difference));
        }
    }
    return peak;
}

const MobileRowResult* find_row(const MobileComparison& comparison, const std::string& id) {
    for (const auto& row : comparison.rows) {
        if (row.sample.id == id) return &row;
    }
    return nullptr;
}

// ---------------------------------------------------------------------------
// Independent refined-grid reference (test-only, own RK4 implementation).
// ---------------------------------------------------------------------------
class FineReference {
public:
    struct Point { double time, value; };
    using Series = std::vector<Point>;

    FineReference(const Config& config, int refine) : c_(config), f_(refine) {
        nx_ = c_.nx * f_;
        ny_ = c_.ny * f_;
        dx_ = c_.width / static_cast<double>(nx_);
        dy_ = c_.height / static_cast<double>(ny_);
        n_ = nx_ * ny_;
        material_.assign(n_, 0);
        capacity_.assign(n_, 0.0);
        temperature_.assign(n_, c_.blocks.front().initial);
        for (const auto& block : c_.blocks) {
            const auto& material = c_.materials[block.material];
            for (std::size_t y = block.y0 * f_; y < block.y1 * f_; ++y) {
                for (std::size_t x = block.x0 * f_; x < block.x1 * f_; ++x) {
                    const auto cell = y * nx_ + x;
                    material_[cell] = block.material;
                    capacity_[cell] = dx_ * dy_ * material.capacity;
                    temperature_[cell] = block.initial;
                }
            }
        }
        for (std::size_t y = 0; y < ny_; ++y) {
            for (std::size_t x = 0; x < nx_; ++x) {
                const auto cell = y * nx_ + x;
                const auto& m = c_.materials[material_[cell]];
                if (x + 1 < nx_) {
                    const auto other = cell + 1;
                    links_.push_back({cell, other, conductance(m.kx,
                        c_.materials[material_[other]].kx, dx_, dy_)});
                } else {
                    exterior_[1].push_back({cell, dy_, 0.5 * dx_ / m.kx});
                }
                if (y + 1 < ny_) {
                    const auto other = cell + nx_;
                    links_.push_back({cell, other, conductance(m.ky,
                        c_.materials[material_[other]].ky, dy_, dx_)});
                } else {
                    exterior_[3].push_back({cell, dx_, 0.5 * dy_ / m.ky});
                }
                if (x == 0) exterior_[0].push_back({cell, dy_, 0.5 * dx_ / m.kx});
                if (y == 0) exterior_[2].push_back({cell, dx_, 0.5 * dy_ / m.ky});
            }
        }
    }

    void run(const std::vector<std::pair<std::size_t, std::size_t>>& anchors,
        std::vector<Series>& series) {
        series.assign(anchors.size(), {});
        for (std::size_t a = 0; a < anchors.size(); ++a) {
            series[a].push_back({0.0, average(anchors[a].first, anchors[a].second)});
        }
        std::vector<double> k1(n_), k2(n_), k3(n_), k4(n_), u1(n_), u2(n_), u3(n_);
        double time = 0;
        for (const auto& stage : c_.stages) {
            const double duration = stage.end - time;
            const std::size_t steps = std::max<std::size_t>(1,
                static_cast<std::size_t>(std::ceil(duration / 0.005)));
            const double dt = duration / static_cast<double>(steps);
            for (std::size_t step = 0; step < steps; ++step) {
                slopes(stage, temperature_, k1);
                for (std::size_t i = 0; i < n_; ++i) u1[i] = temperature_[i] + 0.5 * dt * k1[i];
                slopes(stage, u1, k2);
                for (std::size_t i = 0; i < n_; ++i) u2[i] = temperature_[i] + 0.5 * dt * k2[i];
                slopes(stage, u2, k3);
                for (std::size_t i = 0; i < n_; ++i) u3[i] = temperature_[i] + dt * k3[i];
                slopes(stage, u3, k4);
                for (std::size_t i = 0; i < n_; ++i) {
                    temperature_[i] += dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
                }
                time += dt;
                for (std::size_t a = 0; a < anchors.size(); ++a) {
                    series[a].push_back({time, average(anchors[a].first, anchors[a].second)});
                }
            }
        }
    }

    static double sample_series(const Series& series, double when) {
        if (when <= series.front().time) return series.front().value;
        for (std::size_t i = 1; i < series.size(); ++i) {
            if (when <= series[i].time) {
                const auto& a = series[i - 1];
                const auto& b = series[i];
                const double fraction = (when - a.time) / (b.time - a.time);
                return a.value + fraction * (b.value - a.value);
            }
        }
        return series.back().value;
    }

private:
    struct Link { std::size_t a, b; double conductance; };
    struct Face { std::size_t cell; double area, half_resistance; };

    static double conductance(double k1, double k2, double distance, double area) {
        return area / (0.5 * distance / k1 + 0.5 * distance / k2);
    }

    double average(std::size_t cx, std::size_t cy) const {
        double sum = 0;
        std::size_t count = 0;
        for (std::size_t y = cy * f_; y < (cy + 1) * f_; ++y) {
            for (std::size_t x = cx * f_; x < (cx + 1) * f_; ++x) {
                sum += temperature_[y * nx_ + x];
                ++count;
            }
        }
        return sum / static_cast<double>(count);
    }

    void slopes(const Stage& stage, const std::vector<double>& u, std::vector<double>& out) const {
        for (std::size_t i = 0; i < n_; ++i) {
            out[i] = stage.generation / c_.materials[material_[i]].capacity;
        }
        for (const auto& link : links_) {
            const double transfer = link.conductance * (u[link.b] - u[link.a]);
            out[link.a] += transfer / capacity_[link.a];
            out[link.b] -= transfer / capacity_[link.b];
        }
        for (std::size_t side = 0; side < 4; ++side) {
            const auto& boundary = stage.sides[side];
            for (const Face& face : exterior_[side]) {
                double g = 0;
                double ambient = 0;
                if (boundary.kind == BoundaryKind::fixed) {
                    ambient = boundary.ambient;
                    g = face.area / face.half_resistance;
                } else if (boundary.kind == BoundaryKind::film) {
                    ambient = boundary.ambient;
                    g = face.area / (face.half_resistance + 1.0 / boundary.transfer);
                }
                out[face.cell] += g * (ambient - u[face.cell]) / capacity_[face.cell];
            }
        }
    }

    Config c_;
    int f_;
    std::size_t nx_ = 0, ny_ = 0, n_ = 0;
    double dx_ = 0, dy_ = 0;
    std::vector<std::size_t> material_;
    std::vector<double> capacity_, temperature_;
    std::vector<Link> links_;
    std::array<std::vector<Face>, 4> exterior_;
};

Config fixture_config() { return load_config(mobileScene); }

Run fixture_run(const Config& config) {
    Integrator solver(config);
    auto run = solver.begin();
    solver.advance(run, config.stages.size());
    return run;
}

// Known move time/position synthetic case: every located sample must agree with
// the independent refined reference within 0.1 K at its exact sample instant.
void known_trajectory_against_independent_reference() {
    const auto config = fixture_config();
    const auto run = fixture_run(config);
    const auto record = read_mobile(mobileRecordPath);
    const auto locations = read_locations(mobileLocationsPath, record);

    // Truth cell per sample from the localization supplement / proven side.
    std::vector<std::pair<std::size_t, std::size_t>> anchors;
    std::vector<std::size_t> anchor_of_sample(record.samples.size());
    for (std::size_t i = 0; i < record.samples.size(); ++i) {
        const auto& s = record.samples[i];
        std::size_t x = 0, y = 0;
        if (const auto* fix = locations.find_fix(s.probe, s.id)) {
            x = fix->x; y = fix->y;
        } else if (s.kind == LocatorKind::side_anchor) {
            for (const auto& a : record.anchors) {
                if (a.probe == s.probe && a.name == s.anchor_a) { x = a.x; y = a.y; }
            }
        }
        std::size_t index = anchors.size();
        for (std::size_t k = 0; k < anchors.size(); ++k) {
            if (anchors[k].first == x && anchors[k].second == y) index = k;
        }
        if (index == anchors.size()) anchors.push_back({x, y});
        anchor_of_sample[i] = index;
    }

    FineReference reference(config, 2);
    std::vector<FineReference::Series> series;
    reference.run(anchors, series);

    // Direct exact-time sampling through the project integrator.
    std::vector<SampleRequest> requests;
    for (std::size_t i = 0; i < record.samples.size(); ++i) {
        const auto& s = record.samples[i];
        const auto& coord = anchors[anchor_of_sample[i]];
        requests.push_back({s.time, config.cell(coord.first, coord.second)});
    }
    const auto project_values = Integrator(config).sample_points(run.completed, requests);
    double direct_peak = 0;
    for (std::size_t i = 0; i < record.samples.size(); ++i) {
        const double truth = FineReference::sample_series(series[anchor_of_sample[i]],
            record.samples[i].time);
        const double error = std::abs(project_values[i] - truth);
        direct_peak = std::max(direct_peak, error);
        near(project_values[i], truth, 0.1, "exact sample vs independent refined reference");
    }

    // Full comparison pipeline with observations synthesized from the same
    // independent reference (clean instrument, tolerance 0.1 K).
    MobileRecord clean = record;
    for (std::size_t i = 0; i < clean.samples.size(); ++i) {
        clean.samples[i].observed = FineReference::sample_series(series[anchor_of_sample[i]],
            clean.samples[i].time);
    }
    const auto comparison = compare_mobile(config, run, clean, &locations);
    check(comparison.confirmed == clean.samples.size() && comparison.deviation == 0 &&
              comparison.uncertain == 0,
        "clean reference dataset is fully confirmed");
    const double pipeline_peak = peak_hypothesis_error(comparison);
    check(pipeline_peak <= 0.1, "pipeline located residuals within 0.1 K");
    std::cout << "mobile_reference_max_error direct=" << direct_peak
              << " pipeline=" << pipeline_peak << '\n';
}

// The committed fixture carries observations baked from the Python independent
// reference; exercise the original ambiguous material and the located material.
void fixture_classification_and_recheck() {
    Scratch scratch;
    const auto config = fixture_config();
    const auto run = fixture_run(config);
    const auto record = read_mobile(mobileRecordPath);
    const auto locations = read_locations(mobileLocationsPath, record);
    const auto record_bytes = read_file(mobileRecordPath, 512 * 1024);
    const auto location_bytes = read_file(mobileLocationsPath, 64 * 1024);

    const auto old = compare_mobile(config, run, record, nullptr);
    check(old.rows.size() == 11, "eleven mobile readings");
    check(old.confirmed == 7 && old.deviation == 0 && old.uncertain == 4,
        "old material: seven proven/consensus, four suspended");
    check(old.disposition == "held", "old disposition is held");
    for (const char* id : {"s01", "s02", "s03", "s04", "s05", "s06"}) {
        const auto* row = find_row(old, id);
        check(row && row->verdict == MobileVerdict::confirmed,
            std::string("proven-old reading decided: ") + id);
        check(row->basis == "record:side", "direct old-position proof basis");
    }
    const auto* s11 = find_row(old, "s11");
    check(s11 && s11->verdict == MobileVerdict::confirmed &&
              s11->basis == "team-envelope:after",
        "late reading resolved by team interval consensus");
    for (const char* id : {"s07", "s08", "s09", "s10"}) {
        const auto* row = find_row(old, id);
        check(row && row->verdict == MobileVerdict::uncertain,
            std::string("transition reading suspended: ") + id);
        check(row->hypotheses.size() == 2, "two admissible positions retained");
        bool dispute = false, boundary = false;
        for (const auto& reason : row->reasons) {
            dispute = dispute || reason.find("MOVE_TIME_DISPUTE") != std::string::npos;
            boundary = boundary || reason.find("stage-boundary=20") != std::string::npos;
        }
        check(dispute && boundary, "hold reasons name the disputed move and straddled boundary");
    }
    // The hypothesis matching the known truth must already agree within 0.1 K
    // even though the old record cannot formally select it.
    for (const auto& id : {"s07", "s08"}) {
        const auto* row = find_row(old, id);
        const auto& h = row->hypotheses.front().label.find("old") != std::string::npos
            ? row->hypotheses.front() : row->hypotheses.back();
        check(std::abs(h.difference) <= 0.1, std::string("truth old hypothesis within 0.1: ") + id);
    }
    for (const auto& id : {"s09", "s10"}) {
        const auto* row = find_row(old, id);
        const auto& h = row->hypotheses.front().label.find("core") != std::string::npos
            ? row->hypotheses.front() : row->hypotheses.back();
        check(std::abs(h.difference) <= 0.1, std::string("truth core hypothesis within 0.1: ") + id);
    }

    const auto old_verdict = render_mobile_verdict(config, run, record, nullptr, old,
        record_bytes, nullptr);
    const auto old_path = scratch.path / "old.verdict";
    write_once(old_path, old_verdict);
    verify_mobile_verdict(old_path, config, run, record, nullptr, record_bytes, nullptr);

    const auto located = compare_mobile(config, run, record, &locations);
    check(located.confirmed == 11 && located.deviation == 0 && located.uncertain == 0,
        "located material decides every reading");
    check(located.disposition == "complete", "located disposition complete");
    check(peak_hypothesis_error(located) <= 0.1,
        "committed Python-reference observations match C++ reconstruction within 0.1 K");
    const auto located_verdict = render_mobile_verdict(config, run, record, &locations,
        located, record_bytes, &location_bytes);
    const auto located_path = scratch.path / "located.verdict";
    write_once(located_path, located_verdict);
    verify_mobile_verdict(located_path, config, run, record, &locations, record_bytes,
        &location_bytes);

    // After localization arrives, the OLD artifact must still reproduce the
    // earlier result and its suspension reasons from the old materials only.
    verify_mobile_verdict(old_path, config, run, record, nullptr, record_bytes, nullptr);
    const auto old_saved = read_file(old_path, 8 * 1024 * 1024);
    check(old_saved.find("summary 11 7 0 4 held") != std::string::npos,
        "old summary and hold counts preserved");
    check(old_saved.find("MOVE_TIME_DISPUTE") != std::string::npos &&
              old_saved.find("stage-boundary=20") != std::string::npos,
        "old suspension reasons preserved verbatim");
    check(old_saved != located_verdict, "located verdict is a separate new artifact");
    const auto tampered = scratch.path / "tampered.verdict";
    auto damaged = old_verdict;
    damaged[damaged.size() - 2] ^= static_cast<char>(0x01);
    write_once(tampered, damaged);
    rejects([&] {
        verify_mobile_verdict(tampered, config, run, record, nullptr, record_bytes, nullptr);
    }, "checksum");
    std::cout << "fixture_crosscheck_peak_error=" << peak_hypothesis_error(located) << '\n';
}

void track_exposure_preserves_probe_across_materials() {
    const auto config = fixture_config();
    const auto run = fixture_run(config);
    const auto record = read_mobile(mobileRecordPath);
    const auto locations = read_locations(mobileLocationsPath, record);
    const auto comparison = compare_mobile(config, run, record, &locations);
    check(comparison.tracks.size() == 1, "one track ledger per routed meter probe");
    const auto& track = comparison.tracks.front();
    check(track.probe == "rec1" && track.segments.size() == 2,
        "same recorder has two material legs");
    check(track.segments[0].material == "buffer" && track.segments[0].anchor == "old" &&
              near_double(track.segments[0].from, 0, 1e-12) &&
              near_double(track.segments[0].to, 20, 1e-9),
        "buffer leg covers [0,20] at old anchor");
    check(track.segments[1].material == "core" && track.segments[1].anchor == "core" &&
              near_double(track.segments[1].from, 20, 1e-9) &&
              near_double(track.segments[1].to, 30, 1e-9),
        "core leg covers [20,30] at core anchor");
    double above_sum = 0, excess_sum = 0;
    std::uint64_t episodes_sum = 0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (const auto& segment : track.segments) {
        above_sum += segment.exposure.above;
        excess_sum += segment.exposure.excess;
        episodes_sum += segment.exposure.episodes;
        minimum = std::min(minimum, segment.exposure.minimum);
        maximum = std::max(maximum, segment.exposure.maximum);
    }
    near(track.combined.above, above_sum, 1e-12, "combined above duration is the leg sum");
    near(track.combined.excess, excess_sum, 1e-9 * std::max(1.0, excess_sum),
        "combined excess is the leg sum");
    check(track.combined.episodes <= episodes_sum + 1, "episode merge never inflates");
    check(track.combined.minimum == minimum && track.combined.maximum == maximum,
        "combined extrema span both materials");
    check(track.segments[0].exposure.above > 0, "buffer leg contains proven threshold exposure");
    std::cout << "track rec1 episodes=" << track.combined.episodes
              << " above=" << track.combined.above << " excess=" << track.combined.excess
              << " buffer-episodes=" << track.segments[0].exposure.episodes
              << " core-episodes=" << track.segments[1].exposure.episodes << '\n';
}

// Unit-level classification of measurement deviation vs unresolved position.
void classification_rules() {
    const auto config = base(10, 6);
    Integrator solver(config);
    auto run = solver.begin();
    solver.advance(run, 1);

    MobileRecord record;
    record.anchors = {{"mv", "a", 2, 2}, {"mv", "b", 7, 4}};
    record.routes = {{"mv", "a", "b"}};
    record.meters = {{"mv", 7.0, 100.0}};
    record.teams = {{"mv", "t1", 0.05}, {"mv", "t2", 0.25}};
    auto sample = [](const std::string& id, double t, double observed, double tol,
                     LocatorKind kind, std::size_t x, std::size_t y,
                     const std::string& aa, const std::string& bb) {
        MobileSample s;
        s.probe = "mv"; s.id = id; s.time = t; s.observed = observed; s.tolerance = tol;
        s.kind = kind; s.x = x; s.y = y; s.anchor_a = aa; s.anchor_b = bb;
        return s;
    };
    record.samples = {
        sample("u1", 0.1, 4.0, 0.01, LocatorKind::at_cell, 2, 2, "", ""),
        sample("u2", 0.1, 4.5, 0.1, LocatorKind::at_cell, 2, 2, "", ""),
        sample("u3", 0.1, 4.0, 0.1, LocatorKind::among_anchors, 0, 0, "a", "b"),
        sample("u4", 0.02, 4.0, 0.1, LocatorKind::among_anchors, 0, 0, "a", "b"),
        sample("u5", 0.3, 4.0, 0.1, LocatorKind::among_anchors, 0, 0, "a", "b"),
        sample("u6", 0.15, 4.0, 0.1, LocatorKind::among_anchors, 0, 0, "a", "b"),
    };

    const auto old = compare_mobile(config, run, record, nullptr);
    check(old.confirmed == 3 && old.deviation == 1 && old.uncertain == 2,
        "unit classification counts");
    check(old.disposition == "deviation-held", "deviation plus hold disposition");
    check(find_row(old, "u1")->verdict == MobileVerdict::confirmed, "exact match confirmed");
    check(find_row(old, "u2")->verdict == MobileVerdict::deviation,
        "located but out of tolerance is measurement deviation");
    check(find_row(old, "u3")->verdict == MobileVerdict::uncertain, "bare among is uncertain");
    check(find_row(old, "u4")->basis == "team-envelope:before", "early consensus side");
    check(find_row(old, "u5")->basis == "team-envelope:after", "late consensus side");
    check(find_row(old, "u6")->verdict == MobileVerdict::uncertain &&
              find_row(old, "u6")->reasons[0] == "MOVE_TIME_DISPUTE",
        "inside team disagreement band is time-uncertain");

    LocationResolution located;
    located.moves.push_back({"mv", 0.15});
    const auto resolved = compare_mobile(config, run, record, &located);
    check(resolved.confirmed == 5 && resolved.deviation == 1 && resolved.uncertain == 0,
        "confirmed move resolves every candidate reading");
    check(resolved.disposition == "deviation", "only the biased reading remains");
    check(find_row(resolved, "u6")->basis == "location:move", "move instant resolves band");
    check(resolved.tracks.size() == 1 && resolved.tracks.front().segments.size() == 2,
        "resolved move builds two material legs");
}

void parser_and_input_errors() {
    Scratch scratch;
    const auto good = read_mobile(mobileRecordPath);
    check(good.anchors.size() == 2 && good.teams.size() == 2 && good.samples.size() == 11 &&
              good.routes.size() == 1 && good.meters.size() == 1,
        "fixture mobile record parsed completely");
    const auto locations = read_locations(mobileLocationsPath, good);
    check(locations.moves.size() == 1 && locations.fixes.size() == 5,
        "locations supplement parsed");

    const auto bad_header = scratch.path / "bad-header.mobile";
    write_once(bad_header, "MOBILE 2\nanchor rec1 old 1 6\n");
    rejects([&] { read_mobile(bad_header); }, "expected MOBILE 1");

    const auto dup_id = scratch.path / "dup-id.mobile";
    write_once(dup_id,
        "MOBILE 1\nanchor p a 0 0\nanchor p b 1 1\nroute p a b\n"
        "sample p x1 1 4 0.1 side a\n"
        "sample p x1 2 4 0.1 side b\n");
    rejects([&] { read_mobile(dup_id); }, "duplicate sample identity");

    const auto unknown_anchor = scratch.path / "unknown-anchor.mobile";
    write_once(unknown_anchor,
        "MOBILE 1\nanchor p a 0 0\n"
        "sample p x1 1 4 0.1 side missing\n");
    const auto config = base(10, 6);
    Integrator solver(config);
    auto run = solver.begin();
    solver.advance(run, 1);
    const auto parsed = read_mobile(unknown_anchor);
    rejects([&] { compare_mobile(config, run, parsed, nullptr); }, "undeclared anchor");

    const auto bad_loc = scratch.path / "bad.locations";
    write_once(bad_loc, "LOCATIONS 1\nlocate rec1 s99 at 1 6\n");
    rejects([&] { read_locations(bad_loc, good); }, "unknown sample");

    const auto dup_move = scratch.path / "dup-move.locations";
    write_once(dup_move, "LOCATIONS 1\nmove rec1 20\nmove rec1 21\n");
    rejects([&] { read_locations(dup_move, good); }, "duplicate location move");

    const auto bad_coord = scratch.path / "bad-coord.mobile";
    write_once(bad_coord, "MOBILE 1\nsample p x1 1 4 0.1 at 99 99\n");
    const auto bad_record = read_mobile(bad_coord);
    rejects([&] { compare_mobile(config, run, bad_record, nullptr); }, "outside grid");

    // Old SURVEY 1 format remains fully supported by the new comparison stack.
    const auto survey = read_survey(fixedSurveyPath);
    check(survey.size() == 6 && survey.front().stage == "warm" &&
              survey.front().probe == "ref-buf",
        "old SURVEY 1 format still parsed");
}

void fixed_certificate_flow() {
    Scratch scratch;
    const auto config = fixture_config();
    const auto run = fixture_run(config);
    const auto survey_bytes = read_file(fixedSurveyPath, 256 * 1024);
    const auto survey = parse_survey(survey_bytes);
    const auto results = compare_survey(config, run, survey);
    std::size_t within = 0;
    double peak = 0;
    for (const auto& row : results) {
        if (row.within) ++within;
        peak = std::max(peak, std::abs(row.difference));
    }
    check(within == results.size(), "independent fixed-probe comparisons all confirmed");
    check(peak <= 0.15, "fixed probe stage-end agreement within survey bound");
    const auto certificate = render_certificate(config, run, survey, survey_bytes, results);
    const auto cert_path = scratch.path / "fixed.cert";
    write_once(cert_path, certificate);
    verify_certificate(cert_path, config, fixedSurveyPath);

    const auto tampered = scratch.path / "tampered.cert";
    auto damaged = certificate;
    damaged[damaged.size() - 2] ^= static_cast<char>(0x01);
    write_once(tampered, damaged);
    rejects([&] { verify_certificate(tampered, config, fixedSurveyPath); }, "checksum");

    // A different survey record (one observation altered) must fail the bound
    // fingerprint even though the certificate itself is untouched.
    auto changed_points = survey;
    changed_points.back().observed += 5.0;
    std::ostringstream changed_bytes;
    changed_bytes.imbue(std::locale::classic());
    changed_bytes << "SURVEY 1\n";
    for (const auto& point : changed_points) {
        changed_bytes << point.stage << ' ' << point.probe << ' ' << point.observed << ' '
                      << point.tolerance << '\n';
    }
    const auto changed_survey = scratch.path / "changed.survey";
    write_once(changed_survey, changed_bytes.str());
    rejects([&] { verify_certificate(cert_path, config, changed_survey); },
        "survey does not match");
    std::cout << "fixed_certificate_rows=" << results.size() << " peak_error=" << peak << '\n';
}
}  // namespace

void mobile() {
    known_trajectory_against_independent_reference();
    fixture_classification_and_recheck();
    track_exposure_preserves_probe_across_materials();
    classification_rules();
    parser_and_input_errors();
    fixed_certificate_flow();
    std::cout << "mobile suite passed\n";
}
