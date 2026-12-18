import math
import unittest

from opendbc.car.structs import car
from openpilot.common.constants import CV
from openpilot.selfdrive.car.cruise import VCruiseHelper, V_CRUISE_INITIAL
from openpilot.cereal import custom
from openpilot.sunnypilot.selfdrive.car.cluster_speed import ClusterSpeedRatio, cluster_set_speed_enabled, RATIO_MIN

ButtonEvent = car.CarState.ButtonEvent
ButtonType = car.CarState.ButtonEvent.Type
DT = 0.05  # plannerd


def hyundai_cp(**kwargs):
  return car.CarParams(**{"brand": "hyundai", "openpilotLongitudinalControl": True, "pcmCruise": False, **kwargs})


def cluster_kph(wheel_kph: float) -> int:
  # what a Palisade 2023 cluster showed against the wheel speed on 2026-12-19 (fit over 20-90 km/h)
  return math.floor(1.022 * wheel_kph + 2.33)


class TestClusterSpeedEnabled(unittest.TestCase):
  def test_enabled(self):
    for kwargs, enabled in (
      ({}, True),
      ({"brand": "toyota"}, False),
      ({"openpilotLongitudinalControl": False}, False),
      ({"pcmCruise": True}, False),
    ):
      with self.subTest(**kwargs):
        self.assertEqual(cluster_set_speed_enabled(hyundai_cp(**kwargs)), enabled)


class TestClusterSpeedRatio(unittest.TestCase):
  def test_disabled_is_unity(self):
    r = ClusterSpeedRatio(hyundai_cp(brand="toyota"), DT)
    self.assertEqual(r.update(27.0, 28.0), 1.0)

  def test_converges_to_wheel_over_cluster(self):
    r = ClusterSpeedRatio(hyundai_cp(), DT)
    self.assertEqual(r.ratio, 1.0)  # no sample yet
    for _ in range(200):
      r.update(26.6, 27.8)
    self.assertAlmostEqual(r.ratio, 26.6 / 27.8, delta=1e-3)

  def test_holds_below_min_speed_and_clips(self):
    r = ClusterSpeedRatio(hyundai_cp(), DT)
    for _ in range(200):
      r.update(26.6, 27.8)
    held = r.ratio
    for v in (0.0, 2.0, 4.9):
      self.assertEqual(r.update(v, v + 1.0), held)
    for _ in range(400):
      r.update(20.0, 40.0)  # implausible cluster reading
    self.assertAlmostEqual(r.ratio, RATIO_MIN, delta=1e-3)

  def test_cruise_shows_set_speed_on_cluster(self):
    for set_kph in (60, 80, 100, 120):
      for enabled in (True, False):
        with self.subTest(set_kph=set_kph, enabled=enabled):
          # the car follows the cruise target with a lag; the cluster updates at 5 Hz in whole km/h
          r = ClusterSpeedRatio(hyundai_cp() if enabled else hyundai_cp(brand="toyota"), DT)
          wheel_kph = set_kph - 20.
          shown = cluster_kph(wheel_kph)
          for i in range(int(120 / DT)):
            if i % 4 == 0:
              shown = cluster_kph(wheel_kph)
            target_kph = set_kph * r.update(wheel_kph * CV.KPH_TO_MS, shown * CV.KPH_TO_MS)
            wheel_kph += (target_kph - wheel_kph) * DT / 3.0
          if enabled:
            self.assertEqual(shown, set_kph)
            self.assertLess(wheel_kph, set_kph - 2.0)
          else:
            self.assertGreaterEqual(shown, set_kph + 3)


class TestSetSpeedCapture(unittest.TestCase):
  def helper(self, CP):
    h = VCruiseHelper(CP, custom.CarParamsSP(pcmCruiseSpeed=True))
    for _ in range(2):
      h.update_v_cruise(car.CarState(cruiseState={"available": False}), enabled=False, is_metric=True)
    return h

  def test_set_takes_cluster_speed(self):
    for enabled in (True, False):
      with self.subTest(enabled=enabled):
        h = self.helper(hyundai_cp() if enabled else hyundai_cp(brand="toyota"))
        h.initialize_v_cruise(car.CarState(vEgo=95.6 * CV.KPH_TO_MS, vEgoCluster=100. * CV.KPH_TO_MS), V_CRUISE_INITIAL)
        self.assertEqual(h.v_cruise_kph, 100 if enabled else 96)

  def test_set_without_cluster_speed_uses_wheel_speed(self):
    h = self.helper(hyundai_cp())
    h.initialize_v_cruise(car.CarState(vEgo=95.6 * CV.KPH_TO_MS), V_CRUISE_INITIAL)
    self.assertEqual(h.v_cruise_kph, 96)

  def test_set_while_on_gas_takes_cluster_speed(self):
    for enabled in (True, False):
      with self.subTest(enabled=enabled):
        h = self.helper(hyundai_cp() if enabled else hyundai_cp(brand="toyota"))
        h.initialize_v_cruise(car.CarState(vEgo=60. * CV.KPH_TO_MS, vEgoCluster=63. * CV.KPH_TO_MS), V_CRUISE_INITIAL)
        CS = car.CarState(vEgo=95.6 * CV.KPH_TO_MS, vEgoCluster=100. * CV.KPH_TO_MS, gasPressed=True, cruiseState={"available": True})
        for pressed in (True, False):  # SET on its release
          CS.buttonEvents = [ButtonEvent(type=ButtonType.decelCruise, pressed=pressed)]
          h.update_v_cruise(CS, enabled=True, is_metric=True)
        self.assertAlmostEqual(h.v_cruise_kph, 100. if enabled else 95.6, delta=0.06)


if __name__ == "__main__":
  unittest.main()
