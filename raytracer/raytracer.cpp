// A minimal ray tracer in one file: a few spheres on a floor, lit by one
// point light, with shadows, mirror reflections and anti-aliasing. Renders
// on all cores and writes image.bmp.
//
//   g++ -std=c++20 -O2 -Wall -Wextra raytracer.cpp -o raytracer && ./raytracer

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <random>
#include <string>
#include <thread>
#include <variant>
#include <vector>

// points, directions and colours are all the same three doubles
struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;

    constexpr bool operator==(const Vec3&) const = default;
};

using Color = Vec3;   // components in 0..1

constexpr Vec3 operator+(Vec3 a, Vec3 b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

constexpr Vec3 operator-(Vec3 a, Vec3 b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

constexpr Vec3 operator*(double s, Vec3 v) {
    return {s * v.x, s * v.y, s * v.z};
}

constexpr Vec3 operator*(Vec3 v, double s) {
    return s * v;
}

constexpr Vec3 operator/(Vec3 v, double s) {
    return {v.x / s, v.y / s, v.z / s};
}

constexpr double dot(Vec3 a, Vec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

// mirror v in a surface with unit normal n: flip the part along n
constexpr Vec3 reflect(Vec3 v, Vec3 n) {
    return v - 2.0 * dot(v, n) * n;
}

inline double length(Vec3 v) {
    return std::sqrt(dot(v, v));
}

inline Vec3 normalized(Vec3 v) {
    return v / length(v);
}

// all points origin + t * direction with t >= 0
struct Ray {
    Vec3 origin;
    Vec3 direction;   // need not be unit length
};

constexpr Vec3 at(const Ray& ray, double t) {
    return ray.origin + t * ray.direction;
}

struct Hit {
    double t = 0.0;   // distance along the ray, smaller is closer
    Vec3 point;
    Vec3 normal;      // unit length
    Color color;
    double reflectivity = 0.0;   // 0 matte, 1 perfect mirror
};

inline constexpr int max_depth = 5;      // reflections per ray; two facing mirrors would recurse forever
inline constexpr double t_min = 1e-4;    // hits closer than this don't count, so a shadow ray can't hit its own surface

struct Sphere {
    Vec3 center;
    double radius = 1.0;
    Color color;
    double reflectivity = 0.0;
};

struct Plane {
    Vec3 point;    // any point on the plane
    Vec3 normal;   // unit length
    Color color;
    double reflectivity = 0.0;
};

// substitute P(t) into |P - center|^2 = r^2 and solve the quadratic
std::optional<Hit> intersect(const Ray& ray, const Sphere& sphere) {
    const Vec3 oc = ray.origin - sphere.center;
    const double a = dot(ray.direction, ray.direction);
    const double b = 2.0 * dot(oc, ray.direction);
    const double c = dot(oc, oc) - sphere.radius * sphere.radius;
    const double discriminant = b * b - 4.0 * a * c;

    if (discriminant < 0.0) {
        return std::nullopt;
    }

    const double root = std::sqrt(discriminant);
    double t = (-b - root) / (2.0 * a);   // nearer solution first
    if (t <= t_min) {
        t = (-b + root) / (2.0 * a);
    }
    if (t <= t_min) {
        return std::nullopt;
    }

    const Vec3 point = at(ray, t);
    const Vec3 normal = (point - sphere.center) / sphere.radius;
    return Hit{t, point, normal, sphere.color, sphere.reflectivity};
}

// P is on the plane when dot(P - point, normal) == 0; substitute P(t)
std::optional<Hit> intersect(const Ray& ray, const Plane& plane) {
    const double denominator = dot(ray.direction, plane.normal);

    if (std::abs(denominator) < 1e-9) {
        return std::nullopt;   // parallel
    }

    const double t = dot(plane.point - ray.origin, plane.normal) / denominator;
    if (t <= t_min) {
        return std::nullopt;
    }

    return Hit{t, at(ray, t), plane.normal, plane.color, plane.reflectivity};
}

// a Shape holds either a Sphere or a Plane, by value
using Shape = std::variant<Sphere, Plane>;

// std::visit calls the lambda with whichever type is inside; overload resolution picks the right intersect
std::optional<Hit> intersect(const Ray& ray, const Shape& shape) {
    return std::visit(
        [&ray](const auto& concrete_shape) {
            return intersect(ray, concrete_shape);
        },
        shape);
}

struct Scene {
    std::vector<Shape> shapes;
    Vec3 light_position;   // one point light
};

std::optional<Hit> closest_hit(const Ray& ray, const Scene& scene) {
    std::optional<Hit> closest;

    for (const Shape& shape : scene.shapes) {
        const std::optional<Hit> hit = intersect(ray, shape);
        if (hit && (!closest || hit->t < closest->t)) {
            closest = hit;
        }
    }

    return closest;
}

// shoot a ray from the point to the light; anything in between blocks it
bool in_shadow(Vec3 point, const Scene& scene) {
    // direction is not normalised, so the light sits at t = 1
    const Ray shadow_ray{point, scene.light_position - point};

    const std::optional<Hit> blocker = closest_hit(shadow_ray, scene);
    return blocker && blocker->t < 1.0;
}

// Lambert: brightness is the cosine between the normal and the direction to the light
Color shade(const Hit& hit, const Scene& scene) {
    const double ambient = 0.15;   // so shadows aren't pitch black

    if (in_shadow(hit.point, scene)) {
        return ambient * hit.color;
    }

    const Vec3 to_light = normalized(scene.light_position - hit.point);
    const double diffuse = std::max(0.0, dot(hit.normal, to_light));
    const double brightness = ambient + (1.0 - ambient) * diffuse;

    return brightness * hit.color;
}

// sky: white at the horizon, blue overhead
Color background(const Ray& ray) {
    const Vec3 unit = normalized(ray.direction);
    const double blend = 0.5 * (unit.y + 1.0);
    const Color white{1.0, 1.0, 1.0};
    const Color sky_blue{0.5, 0.7, 1.0};
    return (1.0 - blend) * white + blend * sky_blue;
}

// the colour a ray sees; depth is how many more reflections it may take
Color trace(const Ray& ray, const Scene& scene, int depth) {
    const std::optional<Hit> hit = closest_hit(ray, scene);
    if (!hit) {
        return background(ray);
    }

    const Color local = shade(*hit, scene);

    if (hit->reflectivity <= 0.0 || depth <= 0) {
        return local;
    }

    const Ray mirror_ray{hit->point, reflect(ray.direction, hit->normal)};
    const Color mirrored = trace(mirror_ray, scene, depth - 1);

    const double r = hit->reflectivity;
    return (1.0 - r) * local + r * mirrored;
}

struct Image {
    int width = 0;
    int height = 0;
    std::vector<Color> pixels;   // row by row, top row first
};

// Camera at the origin looking down -z, image plane at distance 1. Each
// pixel gets samples_per_pixel rays through random points inside it and
// stores the average: that is the anti-aliasing. One row per call, so rows
// can be rendered on different threads; the scene is only read.
void render_row(const Scene& scene, Image& image, int row, int samples_per_pixel) {
    // one engine per row, seeded with the row number: threads share nothing
    // and the image doesn't depend on which thread did which row
    std::mt19937 engine{static_cast<std::mt19937::result_type>(row)};
    std::uniform_real_distribution<double> offset{0.0, 1.0};

    const int width = image.width;
    const int height = image.height;

    const Vec3 camera_position{0.0, 0.0, 0.0};
    const double aspect = static_cast<double>(width) / height;
    const double half_height = 1.0;
    const double half_width = aspect * half_height;

    for (int col = 0; col < width; ++col) {
        Color sum{0.0, 0.0, 0.0};

        for (int sample = 0; sample < samples_per_pixel; ++sample) {
            const double u = (col + offset(engine)) / width;
            const double v = (row + offset(engine)) / height;

            const double x = (2.0 * u - 1.0) * half_width;
            const double y = (1.0 - 2.0 * v) * half_height;   // row 0 is the top

            const Ray ray{camera_position, Vec3{x, y, -1.0}};
            sum = sum + trace(ray, scene, max_depth);
        }

        const std::size_t index = static_cast<std::size_t>(row) * static_cast<std::size_t>(width)
                                + static_cast<std::size_t>(col);
        image.pixels[index] = sum / samples_per_pixel;
    }
}

// thread k renders rows k, k + n, k + 2n, ... No data race: the scene is
// read-only, every row belongs to exactly one thread, the vector never resizes.
Image render(const Scene& scene, int width, int height, int samples_per_pixel, int thread_count) {
    assert(samples_per_pixel >= 1);
    assert(thread_count >= 1);

    const std::size_t pixel_count = static_cast<std::size_t>(width) * static_cast<std::size_t>(height);
    Image image{width, height, std::vector<Color>(pixel_count)};

    {
        std::vector<std::jthread> workers;
        workers.reserve(static_cast<std::size_t>(thread_count));

        for (int k = 0; k < thread_count; ++k) {
            // k by value: the loop changes it while the thread is already running
            workers.emplace_back([&scene, &image, k, thread_count, samples_per_pixel] {
                for (int row = k; row < image.height; row += thread_count) {
                    render_row(scene, image, row, samples_per_pixel);
                }
            });
        }
    }   // every jthread joins in its destructor

    return image;
}

int to_byte(double component) {
    const double clamped = std::clamp(component, 0.0, 1.0);
    return static_cast<int>(clamped * 255.999);   // 1.0 becomes 255, not 256
}

// BMP stores numbers little-endian; write them byte by byte so the result
// doesn't depend on the machine
void write_u16(std::ostream& out, std::uint16_t value) {
    out.put(static_cast<char>(value & 0xFF));
    out.put(static_cast<char>((value >> 8) & 0xFF));
}

void write_u32(std::ostream& out, std::uint32_t value) {
    out.put(static_cast<char>(value & 0xFF));
    out.put(static_cast<char>((value >> 8) & 0xFF));
    out.put(static_cast<char>((value >> 16) & 0xFF));
    out.put(static_cast<char>((value >> 24) & 0xFF));
}

// 24-bit uncompressed BMP: 14-byte file header, 40-byte info header, then
// the pixels bottom row first as blue, green, red
bool write_bmp(const std::string& path, const Image& image) {
    std::ofstream out{path, std::ios::binary};   // binary, or Windows turns every 10 into 13 10
    if (!out) {
        return false;
    }

    const auto width = static_cast<std::uint32_t>(image.width);
    const auto height = static_cast<std::uint32_t>(image.height);

    const std::uint32_t padding = (4 - (width * 3) % 4) % 4;   // rows are padded to a multiple of 4 bytes
    const std::uint32_t row_bytes = width * 3 + padding;
    const std::uint32_t pixel_bytes = row_bytes * height;
    const std::uint32_t header_bytes = 14 + 40;

    out.put('B');
    out.put('M');
    write_u32(out, header_bytes + pixel_bytes);   // file size
    write_u16(out, 0);
    write_u16(out, 0);
    write_u32(out, header_bytes);                 // offset of the pixel data

    write_u32(out, 40);           // info header size
    write_u32(out, width);
    write_u32(out, height);       // positive: bottom row first
    write_u16(out, 1);            // colour planes
    write_u16(out, 24);           // bits per pixel
    write_u32(out, 0);            // no compression
    write_u32(out, pixel_bytes);
    write_u32(out, 2835);         // pixels per metre, 72 dpi
    write_u32(out, 2835);
    write_u32(out, 0);            // no palette
    write_u32(out, 0);

    for (int row = image.height - 1; row >= 0; --row) {
        for (int col = 0; col < image.width; ++col) {
            const std::size_t index = static_cast<std::size_t>(row) * static_cast<std::size_t>(image.width)
                                    + static_cast<std::size_t>(col);
            const Color& pixel = image.pixels[index];

            out.put(static_cast<char>(to_byte(pixel.z)));
            out.put(static_cast<char>(to_byte(pixel.y)));
            out.put(static_cast<char>(to_byte(pixel.x)));
        }
        for (std::uint32_t i = 0; i < padding; ++i) {
            out.put('\0');
        }
    }

    out.flush();
    return static_cast<bool>(out);
}

bool approx(double a, double b) {
    return std::abs(a - b) < 1e-9;
}

// checked at compile time
static_assert(Vec3{1, 2, 3} + Vec3{4, 5, 6} == Vec3{5, 7, 9});
static_assert(Vec3{4, 5, 6} - Vec3{1, 2, 3} == Vec3{3, 3, 3});
static_assert(2.0 * Vec3{1, 2, 3} == Vec3{2, 4, 6});
static_assert(Vec3{2, 4, 6} / 2.0 == Vec3{1, 2, 3});
static_assert(dot(Vec3{1, 2, 3}, Vec3{4, 5, 6}) == 32.0);
static_assert(at(Ray{Vec3{1, 0, 0}, Vec3{0, 2, 0}}, 3.0) == Vec3{1, 6, 0});
static_assert(reflect(Vec3{1, -1, 0}, Vec3{0, 1, 0}) == Vec3{1, 1, 0});

void run_tests() {
    const Color red{1.0, 0.0, 0.0};
    const Ray forward{Vec3{0, 0, 0}, Vec3{0, 0, -1}};
    const Ray upward{Vec3{0, 0, 0}, Vec3{0, 1, 0}};
    const Ray downward{Vec3{0, 0, 0}, Vec3{0, -1, 0}};

    assert(approx(length(Vec3{3, 4, 0}), 5.0));
    assert(approx(length(normalized(Vec3{3, 4, 12})), 1.0));

    // sphere straight ahead: hit at distance 4, normal facing us
    const Sphere ahead{Vec3{0, 0, -5}, 1.0, red};
    const std::optional<Hit> sphere_hit = intersect(forward, ahead);
    assert(sphere_hit.has_value());
    assert(approx(sphere_hit->t, 4.0));
    assert(approx(sphere_hit->point.z, -4.0));
    assert(approx(sphere_hit->normal.z, 1.0));

    assert(!intersect(upward, ahead).has_value());

    // a sphere behind the camera doesn't count
    const Sphere behind{Vec3{0, 0, 5}, 1.0, red};
    assert(!intersect(forward, behind).has_value());

    // floor at y = -1: straight down hits at 1, straight ahead is parallel
    const Plane floor{Vec3{0, -1, 0}, Vec3{0, 1, 0}, red};
    const std::optional<Hit> plane_hit = intersect(downward, floor);
    assert(plane_hit.has_value());
    assert(approx(plane_hit->t, 1.0));
    assert(!intersect(forward, floor).has_value());
    assert(!intersect(upward, floor).has_value());

    const Shape as_sphere = ahead;
    const Shape as_plane = floor;
    assert(intersect(forward, as_sphere).has_value());
    assert(intersect(downward, as_plane).has_value());

    // of two spheres in line, the nearer one wins
    const Color blue{0.0, 0.0, 1.0};
    const Scene two_spheres{{Sphere{Vec3{0, 0, -9}, 1.0, red}, Sphere{Vec3{0, 0, -5}, 1.0, blue}}, Vec3{0, 0, 0}};
    const std::optional<Hit> nearest = closest_hit(forward, two_spheres);
    assert(nearest.has_value());
    assert(approx(nearest->t, 4.0));
    assert(nearest->color == blue);

    // light straight above: full brightness; straight below: ambient only
    const Hit lit{1.0, Vec3{0, 0, 0}, Vec3{0, 1, 0}, Color{1, 1, 1}};
    const Scene light_above{{}, Vec3{0, 10, 0}};
    const Scene light_below{{}, Vec3{0, -10, 0}};
    assert(approx(shade(lit, light_above).x, 1.0));
    assert(approx(shade(lit, light_below).x, 0.15));

    // a sphere between point and light blocks it
    const Scene blocked{{Sphere{Vec3{0, 5, 0}, 1.0, red}}, Vec3{0, 10, 0}};
    assert(in_shadow(Vec3{0, 0, 0}, blocked));
    assert(approx(shade(lit, blocked).x, 0.15));

    // a sphere beyond the light doesn't
    const Scene beyond_light{{Sphere{Vec3{0, 15, 0}, 1.0, red}}, Vec3{0, 10, 0}};
    assert(!in_shadow(Vec3{0, 0, 0}, beyond_light));
    assert(approx(shade(lit, beyond_light).x, 1.0));

    // looking straight down into a perfect mirror floor shows the sky overhead
    const Color sky_blue{0.5, 0.7, 1.0};
    const Scene mirror_floor{{Plane{Vec3{0, -1, 0}, Vec3{0, 1, 0}, red, 1.0}}, Vec3{0, 10, 0}};
    const Color seen = trace(downward, mirror_floor, max_depth);
    assert(approx(seen.x, sky_blue.x) && approx(seen.y, sky_blue.y) && approx(seen.z, sky_blue.z));

    // depth 0: no reflection, we see the red floor itself
    const Color unmirrored = trace(downward, mirror_floor, 0);
    assert(approx(unmirrored.x, 1.0) && approx(unmirrored.y, 0.0));

    // two facing mirrors: the depth limit makes this return
    const Scene two_mirrors{
        {Plane{Vec3{0, -1, 0}, Vec3{0, 1, 0}, red, 1.0}, Plane{Vec3{0, 1, 0}, Vec3{0, -1, 0}, red, 1.0}},
        Vec3{0, 0, 0}};
    (void)trace(downward, two_mirrors, max_depth);

    const Image small = render(mirror_floor, 4, 3, 8, 1);
    assert(small.width == 4 && small.height == 3);
    assert(small.pixels.size() == 12);

    // fixed seeds: rendering twice, or with more threads, gives identical pixels
    const Image again = render(mirror_floor, 4, 3, 8, 1);
    assert(small.pixels == again.pixels);

    const Image threaded = render(mirror_floor, 4, 3, 8, 4);
    assert(small.pixels == threaded.pixels);

    // an empty scene is all sky: each channel between white and sky blue
    const Image sky_only = render(Scene{{}, Vec3{0, 0, 0}}, 2, 2, 4, 1);
    for (const Color& pixel : sky_only.pixels) {
        assert(pixel.x >= 0.5 && pixel.x <= 1.0);
        assert(pixel.y >= 0.7 && pixel.y <= 1.0);
        assert(approx(pixel.z, 1.0));
    }

    assert(to_byte(0.0) == 0);
    assert(to_byte(1.0) == 255);
    assert(to_byte(-3.0) == 0);
    assert(to_byte(7.0) == 255);

    std::cout << "All tests passed.\n";
}

int main() {
    run_tests();

    // a floor and three spheres; the last number is the reflectivity
    const Scene scene{
        {
            Plane{Vec3{0.0, -1.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Color{0.75, 0.75, 0.70}, 0.25},
            Sphere{Vec3{0.0, 0.0, -4.0}, 1.0, Color{0.85, 0.20, 0.20}, 0.30},
            Sphere{Vec3{-2.2, -0.3, -5.0}, 0.7, Color{0.20, 0.35, 0.85}, 0.80},
            Sphere{Vec3{1.6, -0.5, -3.2}, 0.5, Color{0.25, 0.70, 0.30}, 0.0},
        },
        Vec3{-4.0, 6.0, 1.0},   // light: upper left, slightly behind the camera
    };

    // hardware_concurrency may report 0 for "unknown"
    const int thread_count = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));

    const auto start = std::chrono::steady_clock::now();
    const Image image = render(scene, 640, 360, 16, thread_count);
    const auto stop = std::chrono::steady_clock::now();
    const auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(stop - start);

    std::cout << "Rendered in " << elapsed.count() << " ms with " << thread_count << " thread(s)\n";

    const std::string path = "image.bmp";
    if (!write_bmp(path, image)) {
        std::cerr << "Could not write " << path << ".\n";
        return EXIT_FAILURE;
    }

    std::cout << "Wrote " << path << " (" << image.width << " x " << image.height << ")\n";
    return EXIT_SUCCESS;
}
