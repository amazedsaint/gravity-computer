"""Small, typed experiments with explicit units and model boundaries.

The circuit API needs only the standard library. Numerical backends load
on demand so a minimal installation can still audit a complete addition.
"""
from dataclasses import dataclass
from math import atan2, isfinite, pi

from .core import encode
from .network import Audit, Trace
from .programs import add_unsigned


@dataclass(frozen=True)
class Addition:
    """A modal sum with reversible trace. All energies use the first clock period."""

    result: int
    width: int
    trace: Trace
    energy: Audit

    def bits(self) -> str:
        """Most significant bit first, including the output carry."""
        return format(self.result, f'0{self.width+1}b')


def add(a: int, b: int, *, width: int | None = None) -> Addition:
    """Audit a reversible unsigned addition, retaining all sources and spare ports."""
    if any(type(x) is not int or x < 0 for x in (a, b)):
        raise ValueError('operands must be nonnegative integers')
    needed = max(1, a.bit_length(), b.bit_length())
    if width is None:
        width = needed
    if type(width) is not int or not needed <= width <= 32:
        raise ValueError('width must fit both operands and be in 1..32')

    def word(x: int):
        return [encode((x >> i) & 1) for i in range(width)]

    trace = add_unsigned(word(a), word(b))
    energy = trace.audit()
    total = trace.read('carry') << width
    for i in range(width):
        total |= trace.read(f's{i}') << i
    return Addition(total, width, trace, energy)


@dataclass(frozen=True)
class BalanceReading:
    """Oriented voltages divided by 51.7 mV. Static mirrors, no force model."""

    slots: tuple[float, ...]
    target: float
    target_volts: float
    correct_sign: bool | None


def balance(wheel_urad: float = 440., reference_urad: float = 433.436975, *,
            detector_skew: float = -.01, beam_skew: float = 0.,
            clip_first: bool = False) -> BalanceReading:
    """Compare four exposures with opposing fractional errors on detectors or beams."""
    from .beam_swap import block

    if not all(isfinite(x) for x in (wheel_urad, reference_urad, detector_skew, beam_skew)):
        raise ValueError('angles and skews must be finite')
    if max(abs(wheel_urad), abs(reference_urad)) > 700:
        raise ValueError('use angles within the calibrated ±700 microradian range')
    if max(abs(detector_skew), abs(beam_skew)) >= 1 or type(clip_first) is not bool:
        raise ValueError('use fractional skews below one in magnitude and a boolean limiter')
    slots, value = block(wheel_urad*1e-6, reference_urad*1e-6,
                         gains=(1+detector_skew, 1-detector_skew),
                         beam_skew=beam_skew, clip_first=clip_first)
    h = float(value)
    sign = None if wheel_urad == reference_urad else h*(wheel_urad-reference_urad) > 0
    return BalanceReading(tuple(map(float, slots)), h, .0517*h, sign)


@dataclass(frozen=True)
class WaveReading:
    """Numerical projections for prescribed 900 Hz packets, without other beams."""

    length_m: float
    radius_m: float
    half_time_s: float
    clock_error_s: float
    seed: float
    overlap: float
    phase_rad: float
    child_magnitudes: tuple[float, ...]
    output_magnitudes: tuple[tuple[float, ...], ...]
    inputs_in_band: bool
    nodes: int
    quadrature_difference: float


def wave(*, length_m: float = 3e10, radius_m: float | None = None,
         half_time_s: float | None = None, clock_error_s: float = 0.,
         seed: float = .68) -> WaveReading:
    """Measure two signals using SI windows and check numerical resolution.

    The convergence diagnostic compares refinements and a second quadrature.
    It is not an interval enclosure. Input band membership is a magnitude test.
    """
    from .packet_link import B, D, HZ, K, R, T, feed, overlap

    omega = 2*pi*HZ
    radius = R/(K*B) if radius_m is None else radius_m
    half_time = T/(omega*D) if half_time_s is None else half_time_s
    if not all(isfinite(x) for x in (length_m, radius, half_time, clock_error_s, seed)):
        raise ValueError('all wave parameters must be finite')
    if not .646 <= seed <= .714 or length_m < 0 or min(radius, half_time) <= 0:
        raise ValueError('use seed 0.646..0.714, nonnegative length and positive windows')
    x, t = radius*K*B, half_time*omega*D
    # These limits describe the numerical grid, not a physical exclusion.
    if max(x, t, length_m*K*B**2/2, abs(clock_error_s)*omega*D) > 120:
        raise ValueError('outside the SDK quadrature range, use packet_link.overlap with a refinement study')
    params = dict(length=length_m, radius=x, time=t, delay=clock_error_s)
    last = overlap(n=24, **params)
    for n in (48, 96, 192):
        z = overlap(n=n, **params)
        delta = max(abs(z-last), abs(z-overlap(n=n, method='spectrum', **params)))
        if delta <= 1e-9:
            break
        last = z
    else:
        raise ArithmeticError('quadratures did not converge to the requested tolerance')
    incoming, outputs = feed(seed, n=n, **params)
    children = tuple(map(float, abs(incoming)))
    measured = tuple(tuple(map(float, row)) for row in abs(outputs))
    return WaveReading(length_m, radius, half_time, clock_error_s, seed, abs(z),
                       atan2(z.imag, z.real), children, measured,
                       all(.646 <= a <= .714 for a in children), n, delta)


@dataclass(frozen=True)
class PacketShape:
    """Gaussian selection along one path, excluding scalar carrier coupling."""
    arms: str
    widths: tuple[float, ...]
    round_overlap: float
    log_norm_ratio: float


def packet(arms: str, *, alternate: bool = True) -> PacketShape:
    """Track principal widths in pump radii and log L² transmission from a round seed."""
    if (not isinstance(arms,str) or not arms or set(arms)-set('12')
            or type(alternate) is not bool):
        raise ValueError("provide a nonempty path of 1 and 2 and a boolean alternate flag")
    from .shape import ROLLS, select
    import numpy as np
    from math import log

    k = np.eye(3)
    attenuation = 0.
    for depth,bit in enumerate(arms):
        arm = int(bit)
        step = select(k,arm,roll=ROLLS[depth%2 if alternate else 0][arm-1])
        attenuation += log(step.norm_ratio)
        k = step.precision
    return PacketShape(arms,tuple(map(float,1/np.sqrt(np.linalg.eigvalsh(k)))),
                       step.round_overlap,attenuation)
