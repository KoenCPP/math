// Classical fourth-order Runge-Kutta, plotted with SFML 3.
// Esc quits.

#include <SFML/Graphics.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <format>
#include <limits>
#include <vector>

// ============================================================================
// Integrator
// ============================================================================

template <std::size_t N>
using State = std::array<double, N>;

// The right-hand side of y' = f(t, y): anything callable as rhs(t, y) -> State<N>.
template <typename F, std::size_t N>
concept Rhs = requires(F& rhs, double t, const State<N>& y) {
    { rhs(t, y) } -> std::convertible_to<State<N>>;
};

// y + a * k
template <std::size_t N>
State<N> axpy(double a, const State<N>& k, const State<N>& y) {
    State<N> r;
    for (std::size_t i = 0; i < N; ++i) r[i] = y[i] + a * k[i];
    return r;
}

template <std::size_t N, Rhs<N> F>
State<N> rk4_step(F& rhs, double t, const State<N>& y, double h) {
    const State<N> k1 = rhs(t, y);
    const State<N> k2 = rhs(t + h / 2, axpy(h / 2, k1, y));
    const State<N> k3 = rhs(t + h / 2, axpy(h / 2, k2, y));
    const State<N> k4 = rhs(t + h, axpy(h, k3, y));
    State<N> r;
    for (std::size_t i = 0; i < N; ++i)
        r[i] = y[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return r;
}

template <std::size_t N>
struct Solution {
    std::vector<double>   t;
    std::vector<State<N>> y;

    std::vector<double> component(std::size_t i) const {
        std::vector<double> out(y.size());
        for (std::size_t n = 0; n < y.size(); ++n) out[n] = y[n][i];
        return out;
    }
};

// Equal steps of at most h, chosen so the last point lands exactly on t1.
template <std::size_t N, Rhs<N> F>
Solution<N> integrate(F rhs, double t0, double t1, State<N> y, double h) {
    const auto   steps = static_cast<std::size_t>(std::ceil((t1 - t0) / h - 1e-9));
    const double dt    = (t1 - t0) / static_cast<double>(steps);

    Solution<N> sol;
    sol.t.push_back(t0);
    sol.y.push_back(y);
    for (std::size_t n = 1; n <= steps; ++n) {
        y = rk4_step(rhs, t0 + (n - 1) * dt, y, dt);
        sol.t.push_back(t0 + n * dt);
        sol.y.push_back(y);
    }
    return sol;
}

// ============================================================================
// Plotting: curves scaled to fill the window, grey lines at x = 0 and y = 0.
// No text; the axis ranges go in the window title.
// ============================================================================

struct Curve {
    std::vector<double> x, y;
    sf::Color           colour;
};

struct Bounds { double x0, x1, y0, y1; };

Bounds bounds(const std::vector<Curve>& curves) {
    const double inf = std::numeric_limits<double>::infinity();
    Bounds b{inf, -inf, inf, -inf};
    for (const Curve& c : curves)
        for (std::size_t i = 0; i < c.x.size(); ++i) {
            b.x0 = std::min(b.x0, c.x[i]); b.x1 = std::max(b.x1, c.x[i]);
            b.y0 = std::min(b.y0, c.y[i]); b.y1 = std::max(b.y1, c.y[i]);
        }
    return b;
}

void draw(sf::RenderTarget& target, const std::vector<Curve>& curves, const Bounds& b) {
    const sf::Vector2f size(target.getSize());
    const auto toPixel = [&](double x, double y) {
        const auto fx = static_cast<float>((x - b.x0) / (b.x1 - b.x0));
        const auto fy = static_cast<float>((y - b.y0) / (b.y1 - b.y0));
        return sf::Vector2f(size.x * (0.05f + 0.9f * fx), size.y * (0.95f - 0.9f * fy));
    };

    target.clear(sf::Color::White);

    const sf::Color grey(200, 200, 200);
    sf::VertexArray axes(sf::PrimitiveType::Lines);
    axes.append({toPixel(b.x0, 0), grey}); axes.append({toPixel(b.x1, 0), grey});
    axes.append({toPixel(0, b.y0), grey}); axes.append({toPixel(0, b.y1), grey});
    target.draw(axes);

    for (const Curve& c : curves) {
        sf::VertexArray line(sf::PrimitiveType::LineStrip);
        for (std::size_t i = 0; i < c.x.size(); ++i) line.append({toPixel(c.x[i], c.y[i]), c.colour});
        target.draw(line);
    }
}

// ============================================================================
int main() {
    // Lotka-Volterra: prey grows and is eaten, predators eat and starve.
    const auto lotkaVolterra = [](double, const State<2>& p) {
        return State<2>{1.1 * p[0] - 0.4 * p[0] * p[1], 0.1 * p[0] * p[1] - 0.4 * p[1]};
    };
    const auto sol = integrate(lotkaVolterra, 0.0, 60.0, State<2>{10.0, 10.0}, 0.01);

    const std::vector<Curve> curves{
        {sol.t, sol.component(0), sf::Color::Green},   // prey
        {sol.t, sol.component(1), sf::Color::Red},     // predators
    };
    const Bounds b = bounds(curves);

    sf::RenderWindow window(sf::VideoMode({1000u, 640u}),
        std::format("Lotka-Volterra   t: {:.3g} to {:.3g}   population: {:.3g} to {:.3g}", b.x0, b.x1, b.y0, b.y1));
    window.setFramerateLimit(60);

    while (window.isOpen()) {
        while (const auto event = window.pollEvent()) {
            if (event->is<sf::Event::Closed>()) window.close();
            if (const auto* key = event->getIf<sf::Event::KeyPressed>())
                if (key->code == sf::Keyboard::Key::Escape) window.close();
        }
        draw(window, curves, b);
        window.display();
    }
}
