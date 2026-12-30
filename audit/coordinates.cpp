// Enumerate the original signed choices, using Cartesian coordinates only.
// The first selected sign is +1 to quotient by simultaneous negation.
// Input coordinates are within 1/S, the target is a squared length interval.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

using namespace std;
using Wide = __int128_t;
using Int = int64_t;
constexpr Int S = 1000000000000000LL;
struct Vec {
    Int x, y;
    Vec add(int h, Vec v) const { return {x + h * v.x, y + h * v.y}; }
};
int main() {
    ios::sync_with_stdio(false);
    int n;
    Int lo, hi;
    int cases = 0;
    while (cin >> n >> lo >> hi) {
        if (n != cases + 4 || n > 61 || lo > hi || hi > 16 * S || lo < 0)
            return 1;
        array<Vec, 61> v;
        for (int j = 0; j < n; ++j) {
            if (!(cin >> v[j].x >> v[j].y) || abs(v[j].x) > S || abs(v[j].y) > S)
                return 2;
        }
        const Wide targetLow = Wide(lo) * S, targetHigh = Wide(hi) * S;
        const Wide err = 65 * Wide(S); // per coordinate <=4 scaled units, so <=64 S+32 total
        Int tested = 0, candidates = 0;
        Wide second = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                for (int k = j + 1; k < n; ++k)
                    for (int l = k + 1; l < n; ++l) {
                        for (int w = 0; w < 8; ++w) {
                            const int a = 1 - 2 * (w & 1), b = 1 - 2 * ((w >> 1) & 1),
                                      c = 1 - 2 * ((w >> 2) & 1);
                            auto t = v[i].add(a, v[j]).add(b, v[k]).add(c, v[l]);
                            Wide q = Wide(t.x) * t.x + Wide(t.y) * t.y;
                            ++tested;
                            if (q - err > targetHigh) {
                                cerr << "larger score found at n=" << n << endl;
                                return 3;
                            }
                            if (q + err >= targetLow) {
                                ++candidates;
                                cout << "W " << n << " " << i + 1 << " " << a * (j + 1) << " "
                                     << b * (k + 1) << " " << c * (l + 1) << "\n";
                            } else
                                second = max(second, q + err);
                        }
                    }
        cout << "R " << n << " " << tested << " " << candidates << " "
             << static_cast<Int>((targetLow - second) / S) << "\n";
        ++cases;
    }
    if (cases != 58)
        return 4;
    return 0;
}
