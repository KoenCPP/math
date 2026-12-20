// An M/M/c queue: Poisson arrivals (rate lambda), c identical servers with
// Exp(mu) service times, one FIFO line. Simulated with discrete events and
// compared against the Erlang-C closed forms.
//
//     a   = lambda / mu       offered load
//     rho = a / c             per-server utilisation, stable iff rho < 1
//     C(c, a)                 probability an arrival has to wait (Erlang-C)
//     Lq = C rho / (1 - rho)  Wq = Lq / lambda   W = Wq + 1/mu   L = Lq + a
//
// Run:
//     mmc_queue [--animate] [--speed N] [lambda [mu [c [max_time [seed]]]]]
//     mmc_queue 0.7 1.0 1 100000        an M/M/1
//     mmc_queue --animate 2.4 1.0 3     watch an M/M/3; Space pauses, Up/Down speed, Esc quits

#include <iostream>
#include <iomanip>
#include <queue>
#include <random>
#include <string>
#include <cmath>
#include <functional>
#include <algorithm>
#include <vector>
#include <deque>
#include <format>
#include <utility>

#include <SFML/Graphics.hpp>


enum class EventType { Arrival, Departure };

struct Event {
    double    time;
    EventType type;
    double    arrival_time;    // departures carry their customer's arrival time

    bool operator<(const Event& other) const {   // inverted: priority_queue is a max-heap
        return time > other.time;
    }
};


class MMcSimulator {
public:
    MMcSimulator(double lambda, double mu, int num_servers, unsigned int seed)
        : lambda_(lambda),
          mu_(mu),
          num_servers_(num_servers),
          rng_(seed),
          inter_arrival_dist_(lambda),
          service_time_dist_(mu)
    {
        if (num_servers < 1) {
            std::cerr << "ERROR: num_servers must be >= 1\n";
            std::exit(1);
        }
        if (lambda >= num_servers * mu) {
            std::cerr << "WARNING: lambda (" << lambda
                      << ") >= c*mu (" << num_servers * mu
                      << ") -- the queue is unstable; statistics will diverge.\n";
        }
    }

    using EventCallback = std::function<void(const MMcSimulator&)>;

    // process every event up to `until`, then move the clock there. The
    // live view calls this once per frame; on_event fires after each event.
    void advance_to(double until, const EventCallback& on_event = {}) {
        if (!started_) {
            schedule_next_arrival();
            started_ = true;
        }

        while (!events_.empty() && events_.top().time <= until) {
            Event e = events_.top();
            events_.pop();

            accumulate_time_averages(e.time);   // the counts were flat until now
            current_time_ = e.time;

            if (e.type == EventType::Arrival) handle_arrival();
            else                              handle_departure(e.arrival_time);

            if (on_event) on_event(*this);
        }

        accumulate_time_averages(until);
        current_time_ = until;
    }

    void run(double max_time, const EventCallback& on_event = {}) {
        advance_to(max_time, on_event);
    }

    double avg_num_in_system() const { return area_num_in_system_ / current_time_; }
    double avg_num_in_queue()  const { return area_num_in_queue_  / current_time_; }

    double avg_time_in_system() const {
        return num_completed_ ? total_time_in_system_ / num_completed_ : 0.0;
    }
    double avg_wait_in_queue() const {
        return num_completed_ ? total_wait_in_queue_ / num_completed_ : 0.0;
    }

    double server_utilisation() const {
        return area_servers_busy_ / (num_servers_ * current_time_);
    }

    long long arrivals()    const { return num_arrivals_;  }
    long long completions() const { return num_completed_; }
    double    sim_time()    const { return current_time_;  }
    int       num_servers() const { return num_servers_;   }

    int       num_busy_servers() const { return num_occupied_servers_;     }
    int       num_in_system()    const { return num_in_system_;            }
    int       queue_size()       const { return static_cast<int>(queue_.size()); }
    double    lambda()           const { return lambda_;                   }
    double    mu()               const { return mu_;                       }

private:
    void schedule_next_arrival() {
        double dt = inter_arrival_dist_(rng_);
        events_.push(Event{ current_time_ + dt, EventType::Arrival, 0.0 });
    }

    void schedule_departure(double customer_arrival_time) {
        double dt = service_time_dist_(rng_);
        events_.push(Event{ current_time_ + dt, EventType::Departure,
                            customer_arrival_time });
    }

    // put a customer on a free server; their wait is known right here
    void dispatch_to_service(double customer_arrival_time) {
        ++num_occupied_servers_;
        double wait = current_time_ - customer_arrival_time;
        total_wait_in_queue_ += wait;
        schedule_departure(customer_arrival_time);
    }

    // between events the counts are constant, so each integral is height * width
    void accumulate_time_averages(double until) {
        double dt = until - current_time_;
        area_num_in_system_  += num_in_system_                        * dt;
        area_num_in_queue_   += static_cast<double>(queue_.size())    * dt;
        area_servers_busy_   += num_occupied_servers_                 * dt;
    }

    void handle_arrival() {
        ++num_arrivals_;
        ++num_in_system_;

        schedule_next_arrival();

        if (num_occupied_servers_ < num_servers_) {
            dispatch_to_service(current_time_);
        } else {
            queue_.push(current_time_);
        }
    }

    void handle_departure(double customer_arrival_time) {
        --num_occupied_servers_;
        ++num_completed_;
        --num_in_system_;

        total_time_in_system_ += current_time_ - customer_arrival_time;

        if (!queue_.empty()) {   // the freed server takes the next in line
            double next_arrival = queue_.front();
            queue_.pop();
            dispatch_to_service(next_arrival);
        }
    }

    double lambda_;
    double mu_;
    int    num_servers_;

    std::mt19937                    rng_;
    std::exponential_distribution<> inter_arrival_dist_;
    std::exponential_distribution<> service_time_dist_;

    double current_time_         = 0.0;
    bool   started_              = false;
    int    num_in_system_        = 0;
    int    num_occupied_servers_ = 0;

    std::priority_queue<Event> events_;
    std::queue<double>         queue_;   // arrival times of the waiting customers

    long long num_arrivals_  = 0;
    long long num_completed_ = 0;

    double area_num_in_system_   = 0.0;
    double area_num_in_queue_    = 0.0;
    double area_servers_busy_    = 0.0;

    double total_time_in_system_ = 0.0;
    double total_wait_in_queue_  = 0.0;
};


// Erlang-C: the probability that an arriving customer must wait, P(N >= c).
// a^k/k! is built up iteratively so nothing overflows.
static double probability_of_waiting(int c, double a) {
    double rho = a / c;
    if (rho >= 1.0) return 1.0;

    double term = 1.0;
    double sum  = 1.0;
    for (int k = 1; k < c; ++k) {
        term *= a / k;     // a^k / k!
        sum  += term;
    }
    term *= a / c;         // a^c / c!
    double last = term / (1.0 - rho);
    return last / (sum + last);
}


// stationary P(N = n): p0 a^n/n! up to c, then geometric with ratio rho
static std::vector<double> stationary_distribution(int c, double a, int n_max) {
    const double rho = a / c;
    std::vector<double> p(n_max + 1, 0.0);
    if (rho >= 1.0) return p;

    double term = 1.0, sum = 1.0;
    for (int k = 1; k < c; ++k) { term *= a / k; sum += term; }
    term *= a / c;
    const double p0 = 1.0 / (sum + term / (1.0 - rho));

    term = 1.0;
    for (int n = 0; n <= n_max; ++n) {
        p[n] = p0 * term;
        term *= (n + 1 < c) ? a / (n + 1) : rho;
    }
    return p;
}

// what the live view remembers between frames
struct View {
    static constexpr double history_seconds = 60.0;

    std::deque<std::pair<double, int>> history;    // (time, N after the event)
    std::vector<double> time_in_state;             // seconds spent with N = n
    double last_t = 0.0;
    int    last_n = 0;

    void account(double t) {
        if (last_n >= static_cast<int>(time_in_state.size())) time_in_state.resize(last_n + 1, 0.0);
        time_in_state[last_n] += t - last_t;
        last_t = t;
    }

    void on_event(const MMcSimulator& sim) {
        account(sim.sim_time());
        last_n = sim.num_in_system();
        history.emplace_back(sim.sim_time(), last_n);
        while (history.size() > 1 && history[1].first < sim.sim_time() - history_seconds)
            history.pop_front();   // keep one entry before the window for the left edge
    }
};

// SFML: (0, 0) is the top-left corner, y points down, everything in pixels
static void label(sf::RenderTarget& target, const sf::Font& font, const std::string& s,
                  float x, float y, sf::Color colour = sf::Color::Black) {
    sf::Text text(font, s, 13);
    text.setFillColor(colour);
    text.setPosition({x, y});
    target.draw(text);
}

static void box(sf::RenderTarget& target, float x, float y, float width, float height,
                sf::Color fill, sf::Color outline = sf::Color::Black) {
    sf::RectangleShape rect({width, height});
    rect.setPosition({x, y});
    rect.setFillColor(fill);
    rect.setOutlineColor(outline);
    rect.setOutlineThickness(1.f);
    target.draw(rect);
}

// one frame of a 1000 x 600 window: header, servers, queue, N(t) plot left, histogram right
static void draw_view(sf::RenderTarget& target, const sf::Font& font, const MMcSimulator& sim,
                      const View& view, double speed, bool paused) {
    const sf::Color grey(170, 170, 170), light(225, 225, 225);
    const int    c       = sim.num_servers();
    const double a       = sim.lambda() / sim.mu();
    const double rho     = a / c;
    const double L       = rho < 1.0 ? probability_of_waiting(c, a) * rho / (1.0 - rho) + a : 0.0;
    const double now     = sim.sim_time();
    const int    busy    = sim.num_busy_servers();
    const int    waiting = sim.queue_size();

    target.clear(sf::Color::White);

    label(target, font, std::format("M/M/{}   lambda = {:g}   mu = {:g}   rho = {:.2f}   t = {:.1f} s   speed {:g}x{}",
                                    c, sim.lambda(), sim.mu(), rho, now, speed, paused ? "   paused" : ""), 20, 15);
    label(target, font, "Space pause   Up/Down speed   Esc quit", 20, 35, grey);

    label(target, font, "servers", 20, 72);
    for (int i = 0; i < c; ++i)
        box(target, 90.f + i * 36.f, 65.f, 28.f, 28.f, i < busy ? grey : sf::Color::White);

    label(target, font, "queue", 20, 110);
    const int shown = std::min(waiting, 50);
    for (int i = 0; i < shown; ++i)
        box(target, 90.f + i * 16.f, 106.f, 12.f, 12.f, grey, grey);
    label(target, font, std::format("{} waiting", waiting), 90.f + shown * 16.f + 10.f, 105);

    // N(t) over the last minute as a step line
    const float  px = 50, py = 170, pw = 560, ph = 380;
    const double t_left = now - View::history_seconds;
    int n_max = std::max(c + 2, static_cast<int>(std::ceil(2.0 * L)));
    for (const auto& [t, n] : view.history) n_max = std::max(n_max, n + 1);
    const auto X = [&](double t) { return px + static_cast<float>((t - t_left) / View::history_seconds) * pw; };
    const auto Y = [&](double n) { return py + ph - static_cast<float>(n / n_max) * ph; };   // flipped: 0 at the bottom

    box(target, px, py, pw, ph, sf::Color::White, light);
    label(target, font, std::format("N(t), number in system, last {:g} s", View::history_seconds), px, py - 22);
    label(target, font, "0", px - 15, py + ph - 8);
    label(target, font, std::to_string(n_max), px - 30, py - 8);

    sf::VertexArray mean(sf::PrimitiveType::Lines);   // grey line at the theoretical mean
    mean.append({{px, Y(L)}, grey});
    mean.append({{px + pw, Y(L)}, grey});
    target.draw(mean);
    label(target, font, std::format("L = {:.2f}", L), px + pw - 60, Y(L) - 18, grey);

    // each event adds a horizontal segment at the old value and a vertical jump to the new one
    sf::VertexArray step(sf::PrimitiveType::LineStrip);
    int n_prev = 0;
    step.append({{X(std::max(t_left, 0.0)), Y(0)}, sf::Color::Black});
    for (const auto& [t, n] : view.history) {
        if (t < t_left) { n_prev = n; step[0].position.y = Y(n); continue; }   // before the window: just the starting height
        step.append({{X(t), Y(n_prev)}, sf::Color::Black});
        step.append({{X(t), Y(n)}, sf::Color::Black});
        n_prev = n;
    }
    step.append({{X(now), Y(n_prev)}, sf::Color::Black});
    target.draw(step);

    // fraction of time in each state (grey) against Erlang-C (black outline)
    const float hx = 660, hy = 170, hw = 320, hh = 380;
    const std::vector<double> theory = stationary_distribution(c, a, n_max);
    double total = 0.0;
    for (double t : view.time_in_state) total += t;
    const auto observed = [&](int n) {
        return (n < static_cast<int>(view.time_in_state.size()) && total > 0.0) ? view.time_in_state[n] / total : 0.0;
    };
    double p_max = 0.0;
    for (int n = 0; n <= n_max; ++n) p_max = std::max({p_max, theory[n], observed(n)});
    p_max *= 1.1;

    box(target, hx, hy, hw, hh, sf::Color::White, light);
    label(target, font, "P(N = n): grey observed, outline Erlang-C", hx, hy - 22);
    label(target, font, "n = 0", hx, hy + hh + 4);
    label(target, font, std::to_string(n_max), hx + hw - 15, hy + hh + 4);

    const float bar = hw / (n_max + 1);
    for (int n = 0; n <= n_max; ++n) {
        const float x = hx + n * bar;
        const float h_obs = static_cast<float>(observed(n) / p_max) * hh;
        if (h_obs > 0.f) box(target, x + 1, hy + hh - h_obs, bar - 2, h_obs, grey, grey);
        const float h_th = static_cast<float>(theory[n] / p_max) * hh;
        box(target, x + 1, hy + hh - h_th, bar - 2, h_th, sf::Color::Transparent);
    }
}


static void print_row(const std::string& label,
                      double simulated, double theoretical) {
    double err = (theoretical != 0.0)
                   ? 100.0 * std::abs(simulated - theoretical) / theoretical
                   : 0.0;
    std::cout << "  " << std::left  << std::setw(28) << label
              << std::right << std::setw(12) << std::fixed << std::setprecision(4)
              << simulated
              << std::setw(14) << theoretical
              << std::setw(10) << std::setprecision(2) << err << " %\n";
}

static void print_results(const MMcSimulator& sim, double lambda, double mu) {
    int    c   = sim.num_servers();
    double a   = lambda / mu;
    double rho = a / c;
    double p_wait = probability_of_waiting(c, a);
    double Lq  = p_wait * rho / (1.0 - rho);
    double Wq  = Lq / lambda;
    double W   = Wq + 1.0 / mu;
    double L   = Lq + a;

    std::cout << "\n=========================  M/M/" << c
              << " SIMULATION RESULTS  =========================\n";
    std::cout << "  Parameters:  lambda = " << lambda
              << "/sec,   mu = " << mu
              << "/sec,   c = " << c
              << ",   a = " << a
              << ",   rho = " << rho << "\n";
    std::cout << "  Erlang-C  P(wait > 0) = " << p_wait << "\n";
    std::cout << "  Simulated time:        " << sim.sim_time() << " seconds\n";
    std::cout << "  Arrivals observed:     " << sim.arrivals() << "\n";
    std::cout << "  Departures observed:   " << sim.completions() << "\n\n";

    std::cout << "  " << std::left << std::setw(28) << "Metric"
              << std::right << std::setw(12) << "Simulated"
              << std::setw(14) << "Theoretical"
              << std::setw(10) << "  Error\n";
    std::cout << "  " << std::string(64, '-') << "\n";

    print_row("L  (avg # in system)",      sim.avg_num_in_system(),  L);
    print_row("Lq (avg # in queue)",       sim.avg_num_in_queue(),   Lq);
    print_row("W  (avg time in system)",   sim.avg_time_in_system(), W);
    print_row("Wq (avg wait in queue)",    sim.avg_wait_in_queue(),  Wq);
    print_row("rho (per-server util.)",    sim.server_utilisation(), rho);

    std::cout << "===============================================================================\n\n";
}


int main(int argc, char** argv) {
    double       lambda      = 2.4;
    double       mu          = 1.0;
    int          num_servers = 3;
    double       max_time    = 100000.0;
    unsigned int seed        = 42;

    bool   animate = false;
    double speed   = 5.0;

    std::vector<std::string> pos;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--animate" || a == "-a") {
            animate = true;
        } else if (a == "--speed" && i + 1 < argc) {
            speed = std::stod(argv[++i]);
        } else if (a == "--help" || a == "-h") {
            std::cout
                << "Usage: " << argv[0]
                << " [--animate] [--speed N] [lambda [mu [c [max_time [seed]]]]]\n";
            return 0;
        } else {
            pos.push_back(a);
        }
    }

    try {
        if (pos.size() > 0) lambda      = std::stod(pos[0]);
        if (pos.size() > 1) mu          = std::stod(pos[1]);
        if (pos.size() > 2) num_servers = std::stoi(pos[2]);
        if (pos.size() > 3) max_time    = std::stod(pos[3]);
        if (pos.size() > 4) seed        = static_cast<unsigned int>(std::stoul(pos[4]));
    } catch (const std::exception& e) {
        std::cerr << "Could not parse arguments: " << e.what() << "\n";
        return 1;
    }

    if (animate && pos.size() <= 3) max_time = 60000.0;

    MMcSimulator sim(lambda, mu, num_servers, seed);

    if (animate) {
        sf::Font font;
        if (!font.openFromFile("C:/Windows/Fonts/arial.ttf")) {
            std::cerr << "font not found\n";
            return 1;
        }

        View view;
        const MMcSimulator::EventCallback on_event = [&view](const MMcSimulator& s) { view.on_event(s); };

        sf::RenderWindow window(sf::VideoMode({1000u, 600u}), "M/M/c queue");
        window.setFramerateLimit(60);
        sf::Clock clock;
        bool paused = false;

        while (window.isOpen()) {
            while (const auto event = window.pollEvent()) {
                if (event->is<sf::Event::Closed>()) window.close();
                if (const auto* key = event->getIf<sf::Event::KeyPressed>()) {
                    using K = sf::Keyboard::Key;
                    if (key->code == K::Escape) window.close();
                    if (key->code == K::Space)  paused = !paused;
                    if (key->code == K::Up)     speed *= 2.0;
                    if (key->code == K::Down)   speed /= 2.0;
                }
            }

            // simulated time runs at `speed` times real time
            const double real_seconds = clock.restart().asSeconds();
            if (!paused && sim.sim_time() < max_time)
                sim.advance_to(std::min(max_time, sim.sim_time() + real_seconds * speed), on_event);
            view.account(sim.sim_time());

            draw_view(window, font, sim, view, speed, paused);
            window.display();
        }
    } else {
        sim.run(max_time);
    }

    print_results(sim, lambda, mu);
    return 0;
}
