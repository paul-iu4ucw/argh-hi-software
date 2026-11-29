import numpy as np
import pytest

from arghhi.analysis import (R0_KPC, V0_KMS, noise_vs_time, outer_peak, outer_position,
                             radial_velocity, rotation_point, terminal_velocity)

V = np.arange(-120.0, 121.0)


def gauss(centre, sigma, amplitude=0.05):
    return amplitude * np.exp(-0.5 * ((V - centre) / sigma) ** 2)


def test_terminal_velocity():
    profile = np.where((V > -10) & (V < 60), 0.03, 0.0)
    assert terminal_velocity(V, profile) == pytest.approx(59, abs=1)
    assert np.isnan(terminal_velocity(V, np.zeros_like(V)))


def test_tangent_point():
    radius, speed = rotation_point(30, 100)
    assert radius == pytest.approx(R0_KPC / 2)
    assert speed == pytest.approx(100 + V0_KMS / 2)


def test_outer_peak():
    assert outer_peak(V, gauss(-60, 8)) == pytest.approx(-60, abs=1)
    assert np.isnan(outer_peak(V, gauss(0, 20)))  # solo l'ala del picco locale


def test_outer_position_is_consistent_with_rotation_law():
    radius, distance, z = outer_position(50, 0, -60)
    assert radius > R0_KPC and z == 0
    assert V0_KMS * np.sin(np.radians(50)) * (R0_KPC / radius - 1) == pytest.approx(-60)
    assert distance ** 2 + R0_KPC ** 2 - 2 * distance * R0_KPC * np.cos(np.radians(50)) == pytest.approx(radius ** 2)
    assert outer_position(50, 0, 20) is None


def test_velocity_along_line_of_sight():
    l = 55
    d_tan = R0_KPC * np.cos(np.radians(l))
    v, radius = radial_velocity(l, 0, np.array([0, d_tan, 2 * d_tan, 14]))
    assert v[[0, 2]] == pytest.approx(0, abs=1e-9)  # Sole e secondo incrocio della sua orbita
    assert radius[2] == pytest.approx(R0_KPC)
    assert v[1] == pytest.approx(V0_KMS * (1 - np.sin(np.radians(l))))
    assert v[3] < 0


def test_white_noise_follows_radiometer_law():
    data = np.random.default_rng(0).normal(0, 1, (2048, 30))
    values = dict(noise_vs_time(data, slice(None), np.ones(2048, bool), [1, 16]))
    assert values[1] / values[16] == pytest.approx(4, rel=0.1)
