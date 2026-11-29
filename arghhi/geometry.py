"""Coordinate del puntamento fisso e correzione di velocita' verso il Local Standard of Rest."""
import numpy as np
import astropy.units as u
from astropy.coordinates import FK4, AltAz, EarthLocation, SkyCoord
from astropy.time import Time

V_SUN_KMS = 20.0  # moto solare standard (LSR cinematico)


def _solar_apex():
    """Apice solare: 18h, +30 gradi (B1900), portato in ICRS."""
    apex = SkyCoord(ra=270 * u.deg, dec=30 * u.deg, frame=FK4(equinox="B1900")).icrs
    return apex.cartesian.xyz.value


def geometry(t_unix, cfg, step_s=60.0):
    """Per ogni istante: ra, dec, l, b (gradi) e vcorr (km/s) tale che v_lsr = v_topo + vcorr.

    Calcolo esatto ogni step_s secondi, interpolazione per gli altri istanti.
    """
    t_unix = np.asarray(t_unix, float)
    knots = np.arange(t_unix.min(), t_unix.max() + step_s, step_s)
    site = EarthLocation(lat=cfg.lat_deg * u.deg, lon=cfg.lon_deg * u.deg, height=cfg.height_m * u.m)
    times = Time(knots, format="unix")
    altaz = SkyCoord(az=np.full(knots.size, cfg.az_deg) * u.deg,
                     alt=np.full(knots.size, cfg.el_deg) * u.deg,
                     frame=AltAz(obstime=times, location=site))
    icrs = altaz.icrs
    direction = SkyCoord(ra=icrs.ra, dec=icrs.dec, frame="icrs")
    gal = direction.galactic
    v_bary = direction.radial_velocity_correction("barycentric", obstime=times, location=site)
    v_sun = V_SUN_KMS * (_solar_apex() @ direction.cartesian.xyz.value)
    vcorr = v_bary.to_value(u.km / u.s) + v_sun

    def angle(values):
        return np.degrees(np.interp(t_unix, knots, np.unwrap(np.radians(values)))) % 360

    return dict(ra=angle(direction.ra.deg), dec=np.interp(t_unix, knots, direction.dec.deg),
                l=angle(gal.l.deg), b=np.interp(t_unix, knots, gal.b.deg),
                vcorr=np.interp(t_unix, knots, vcorr))
