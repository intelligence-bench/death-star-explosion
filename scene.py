#!/usr/bin/env python3
"""scene.py - turns settings.txt into what the programs need. run.sh calls it:
  scene.py name MODE                     the name of this version: the mode, and whatever differs from the video
  scene.py plan MODE CARD_GB OUT         writes OUT/camera.txt and prints the settings of the calculation (code/film.cu)
  scene.py lens OUT                      reads how bright the pictures are (OUT/light.txt) and writes how the lens reacts to that (OUT/lens.txt)
Only Python itself is needed."""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FPS, FRAMES, GOES = 24, 178, 1.0  # pictures a second; pictures; s: when the reactor goes
VIDEO = dict(ENERGY='1e26', START='0 0 0', SEED='6', TURN='0', ZOOM='1', CELLS='auto')

# --- settings


def stop(why):
    sys.exit('settings.txt: ' + why)


def settings():
    s = dict(VIDEO)
    for line in open(os.path.join(HERE, 'settings.txt'), encoding='utf-8'):
        line = line.split('#')[0].strip()
        if not line:
            continue
        name, _, value = (q.strip() for q in line.partition('='))
        if name not in VIDEO or not value:
            stop('I do not understand "%s"' % line)
        s[name] = ' '.join(value.replace(',', ' ').split())
    return s


def number(s, name, low, high):
    try:
        v = float(s[name])
    except ValueError:
        stop('%s has to be a number, not "%s"' % (name, s[name]))
    if not low <= v <= high:
        stop('%s has to be between %g and %g' % (name, low, high))
    return v


def changed(s):
    return any(s[q] != VIDEO[q] for q in VIDEO if q != 'CELLS')


def start(s):
    try:
        v = [float(q) for q in s['START'].split()]
    except ValueError:
        v = []
    if len(v) != 3:
        stop('START needs three numbers: km to the right, up, and towards you')
    if math.hypot(*v) > 35 or v[2] > 20:
        stop('START can be at most 35 km from the middle of the station, and 20 km towards you: further out, the fire swallows the camera too soon')
    return v


def name(mode):
    s = settings()
    return '_'.join([mode] + ['%s-%s' % (k.lower(), v.replace(' ', ',')) for k, v in s.items() if v != VIDEO[k]])


# --- the camera: as in the video, from about 370 km. It hardly backs away: the ball of gas fills the picture, comes closer and swallows it


def unit(a):
    n = math.sqrt(sum(q * q for q in a))
    return [q / n for q in a]


# Where it stands before it is turned, and its right, up and ahead (the station's axes, z: north); half the height of the picture 1 km ahead
STANDS = unit([0.9802257684783925, 0.0014375915632658144, 0.19787717438209515])
RIGHT = [-0.03592868791034204, 0.9993338258017784, -0.00640577812774852]
UP = [-0.15543850228222678, 0.0007437117623635839, 0.9878452909747925]
AHEAD = [-0.9871919779826511, -0.036487689721263816, -0.15530823257479096]
LENS = 0.3057306814586604
FAR = {-1: 366, 0: 367, 2.5: 371, 3.5: 376, 5: 392, 7.5: 430, 10: 470}  # s after the reactor has gone: km from the middle of the station
ROUND = {-1: 25, 3: 25.6, 8: 28, 25: 37}                                # and degrees round it, to the east


def track(keys, sigma, step=1 / 120):
    """A smooth curve through the keys"""
    t, v = sorted(keys), [keys[k] for k in sorted(keys)]
    slope = [(v[i + 1] - v[i]) / (t[i + 1] - t[i]) for i in range(len(t) - 1)]
    m = [0.0] * len(t)
    for k in range(1, len(t) - 1):
        a, b, h0, h1 = slope[k - 1], slope[k], t[k] - t[k - 1], t[k + 1] - t[k]
        if a * b > 0:
            m[k] = 3 * (h0 + h1) / ((2 * h1 + h0) / a + (h1 + 2 * h0) / b)

    def raw(x):
        x = min(max(x, t[0]), t[-1])
        i = max(k for k in range(len(t) - 1) if t[k] <= x)
        h = t[i + 1] - t[i]
        u = (x - t[i]) / h
        return v[i] * (1 + 2 * u) * (1 - u) ** 2 + m[i] * h * u * (1 - u) ** 2 + v[i + 1] * u * u * (3 - 2 * u) + m[i + 1] * h * u * u * (u - 1)

    n = int(4 * sigma / step)
    w = [math.exp(-.5 * (k * step / sigma) ** 2) for k in range(-n, n + 1)]
    return lambda x: sum(q * raw(x + k * step) for k, q in zip(range(-n, n + 1), w)) / sum(w)


def turned(q, degrees):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    return [q[0] * c - q[1] * s, q[0] * s + q[1] * c, q[2]]


# --- the calculation

MASS = 9.91e17  # kg: of the station


def flies(energy):
    """m/s: how fast the wreck flies, about (as in code/reactor.h)"""
    y = (energy / MASS / 8.5e6) ** .43
    return math.sqrt(2 * y / (1 + y) * energy / MASS)


def plan(mode, card, out):
    s = settings()
    energy, turn, zoom = number(s, 'ENERGY', 5e25, 1e28), number(s, 'TURN', -45, 120), number(s, 'ZOOM', 1, 2.5)
    pace = flies(energy) / flies(1e26)  # so many times faster than in the video everything goes, and so many times slower than reality the film is
    # how large it is drawn and how finely it is calculated: what fits on the card (GB, as it says itself)
    if mode == 'preview':
        wide, high, cells, samples = 960, 540, 256, 8
    elif card >= 90:
        wide, high, cells, samples = 3840, 2160, 512, 8
    elif card >= 60:
        wide, high, cells, samples = 1920, 1080, 512, 8
    elif card >= 44:
        wide, high, cells, samples = 2560, 1440, 384, 8
    else:
        wide, high, cells, samples = 1920, 1080, 320, 8
    if s['CELLS'] != 'auto':
        cells = int(number(s, 'CELLS', 128, 640))
        if cells % 32:
            stop('CELLS has to be a multiple of 32, such as %d' % (round(cells / 32) * 32))
    bits = 400 * (cells / 512) ** 3  # millions of pieces of the station that are followed one by one
    near, far, round_ = start(s), track({t: math.log(d) for t, d in FAR.items()}, .5), track(ROUND, .75)
    with open(os.path.join(out, 'camera.txt.part'), 'w') as f:
        for n in range(FRAMES + 2):
            c = n / FPS - GOES  # s in the film after the reactor has gone; in reality it is c / pace
            by, km = round_(c) + turn, math.exp(far(c))
            p = [q * km for q in turned(STANDS, by)]
            f.write('%d %.5f %.9g ' % (n, c, c / pace) + ' '.join('%.7g' % q for q in (*p, *turned(RIGHT, by), *turned(UP, by), *turned(AHEAD, by), LENS / zoom)) + '\n')
    os.replace(os.path.join(out, 'camera.txt.part'), os.path.join(out, 'camera.txt'))
    at = [sum(a * turned(q, ROUND[-1])[i] for a, q in zip((near[0], near[1], -near[2]), (RIGHT, UP, AHEAD))) for i in range(3)]
    sooner = 1 - .6 * math.hypot(*near) / 80  # it gets out sooner on the side where it starts
    words = dict(E=energy, x=at[0], y=at[1], z=at[2], seed=int(number(s, 'SEED', 0, 1e6)), G=cells, bits=bits, spare=1.5 if card >= 60 else .9, half=180, rate=.275 * pace, notes=.02 / pace, far=120000, w=wide, h=high, samples=samples)
    words['from'] = 3.75 / pace * sooner
    # how the fire is drawn where it is finer than the cells (code/looks.h)
    words.update(varies=1.4, boils=1.7, finest=.1, eddy=32, smaller=.85, veins=.2, bends=.2, chance=6, outside=.45, inside=2, nooks=1, curls=.6, rim=.12)
    if changed(s):
        words['gentle'] = 1  # the fire may light the hull from any side: no seams and blotches there (code/scenery.h)
    print(' '.join('%s=%.9g' % q for q in words.items()))
    says = '%d x %d, %d x %d x %d = %.0f million cells' % (wide, high, cells, cells, cells, cells ** 3 / 1e6)
    says += ', real speed' if abs(pace - 1) < .005 else ', %.3g times slower than reality' % pace if pace > 1 else ', %.3g times faster than reality' % (1 / pace)
    print(says)


# --- the lens. In the video it was set by hand, picture by picture, for this very blast (data/lens.txt), and data/light.txt says how bright the pictures were then. Another blast gets the
# same lens, but when its own light comes, and closed further by as much as it is brighter; and where the fire lights the hull far more than it does in the video, the lens closes
# for that place alone (local in code/post.h), or the hull would be one blank patch there


def table(name):
    return [[float(q) for q in line.split()] for line in open(name) if line.strip()]


def smooth(v, wide):
    n = int(4 * wide) + 1
    w = [math.exp(-.5 * (k / wide) ** 2) for k in range(-n, n + 1)]
    return [sum(q * v[min(max(i + k, 0), len(v) - 1)] for k, q in zip(range(-n, n + 1), w)) / sum(w) for i in range(len(v))]


def passes(v, level):
    """when v gets above this level for good enough, in pictures and parts of them; None: never"""
    for i in range(1, len(v)):
        if v[i] >= level > v[i - 1]:
            return i - 1 + (level - v[i - 1]) / (v[i] - v[i - 1])
    return None


def lens(out):
    then, now, by_hand = table(os.path.join(HERE, 'data', 'light.txt')), table(os.path.join(out, 'light.txt')), table(os.path.join(HERE, 'data', 'lens.txt'))
    log = lambda q: math.log2(max(q, .01))
    # when: the first light; fire over half of the picture's brightness; nearly all of it
    points = []
    for column, level in (2, 0.), (1, 0.), (1, 12.):
        a, b = (passes([log(row[2]) if column == 2 else row[1] for row in t], level) for t in (then, now))
        if b is None:
            break
        if not points or b > points[-1][0] + .5:
            points.append((b, a))

    def as_then(k):  # which picture of the video this one is like
        if not points:
            return min(k, 50)
        if k <= points[0][0]:
            return max(0, points[0][1] - (points[0][0] - k))
        for (b0, a0), (b1, a1) in zip(points, points[1:]):
            if k <= b1:
                return a0 + (a1 - a0) * (k - b0) / (b1 - b0)
        b, a = points[-1]
        return min(len(then) - 1, a + (k - b))

    at = [as_then(k) for k in range(len(now))]
    between = lambda rows, x, c: rows[int(x)][c] + (rows[min(int(x) + 1, len(rows) - 1)][c] - rows[int(x)][c]) * (x - int(x))
    how = lambda row: sum(log(q) for q in row[3:7]) / 4  # the brightest .5, 2, 5 and 10 per cent
    brighter = smooth([how(row) - how([between(then, x, c) for c in range(9)]) for row, x in zip(now, at)], 2)
    local = int(changed(settings()))
    with open(os.path.join(out, 'lens.txt.part'), 'w') as f:
        for k, (x, more) in enumerate(zip(at, brighter)):
            row = [between(by_hand, x, c) for c in range(len(by_hand[0]))]
            row[0], row[1] = k, 2 ** (between([[math.log2(q[1])] for q in by_hand], x, 0) - more)
            f.write('%d ' % k + ' '.join('%.6g' % q for q in row[1:] + [local]) + '\n')
    os.replace(os.path.join(out, 'lens.txt.part'), os.path.join(out, 'lens.txt'))


if __name__ == '__main__':
    what, rest = sys.argv[1], sys.argv[2:]
    if what == 'name':
        print(name(*rest))
    elif what == 'plan':
        plan(rest[0], float(rest[1]), rest[2])
    elif what == 'lens':
        lens(*rest)
