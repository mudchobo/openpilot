"""Stock-navigation speed cameras and bumps on the blended Palisade, with frames copied from recorded drives."""
from types import SimpleNamespace as NS

import pytest

from opendbc.can import CANParser
from opendbc.car.hyundai.carstate import CarState
from opendbc.car.hyundai.navi_blended import BlendedNaviBumps, BlendedNaviCamera, register_blended_navi

DBC = "hyundai_palisade_2023_generated"
E_CAN = 1
NAVI_HU, SEGMENT, PROLONG = 0x544, 0x40A, 0x40C

CAMERA_30_AT_1048 = bytes.fromhex("7000000018040004")   # kind 0
CAMERA_30_AT_1529 = bytes.fromhex("71000000f905000c")   # kind 1, signal and speed
CAMERA_50_AT_1899 = bytes.fromhex("b10000006b070014")
CAMERA_60_AT_1181 = bytes.fromhex("d10000009d04000c")
CAMERA_30_AT_90 = bytes.fromhex("700000005a000004")     # synthetic: rerouted right in front of a camera
BUMP_AT_393 = bytes.fromhex("0600000089010004")
BUMP_AT_1022 = bytes.fromhex("06000000fe030004")
CURVE_AT_393 = bytes.fromhex("0600000089014000")     # synthetic: same value, other profile type
RESTART = bytes.fromhex("0000000541300000")
RESTART_2ND = bytes.fromhex("0000400541500000")
SEGMENT_AT_171 = bytes.fromhex("ab00000531500000")
LIMIT_80 = bytes.fromhex("5010d12c00000000")
NO_LIMIT = bytes.fromhex("0010d02c00000000")
WARNING_30 = bytes.fromhex("1e10d04c00000000")
WARNING_50 = bytes.fromhex("3210d04c00000000")
BOOTING = b"\xff" * 4 + b"\x00" * 4


class Car:
  def __init__(self, mode=1, distance_time=6.0):
    self.cp = register_blended_navi(CANParser(DBC, [("Navi_HU", 5)], E_CAN))
    self.t = 0
    self.cs = object.__new__(CarState)
    self.cs.__dict__.update(
      blended_navi_camera=BlendedNaviCamera(), blended_navi_bumps=BlendedNaviBumps(), speedcamBumpEndDistance=2.0,
      totalDistance=0.0, speedLimitDistance=0.0, vehicleSpeedCameraDistanceTime=distance_time,
      vehicleNaviCanControl=mode, vehicleNaviCameraTarget=None, vehicleNaviCameraStatusTarget=None, vehicleNaviCameraStatusSpeed=0,
      vehicleNaviSpeedZoneActive=False, speedcamSectionAvgControl=False)
    self.cs._vehicle_navi_is_controlled_access_road = lambda: False

  def drive(self, *frames, meters):
    """Drive with the cluster frame repeated, half a meter per control tick; return the last CarState."""
    for _ in range(round(meters * 2)):
      ret = self.step(*frames, move=0.5)
    return ret

  def step(self, *frames, move=0.0):
    self.t += 10_000_000
    self.cp.update([(self.t, [(ADDRESS.get(f, NAVI_HU), f, E_CAN) for f in frames])])
    navi = self.cp.vl["Navi_HU"]
    camera = navi["SpeedLim_Nav_Cam"] == 1
    ret = NS(speedLimit=navi["SpeedLim_Nav_Clu"] if navi["SpeedLim_Nav_Clu"] < 255 and camera else 0, speedLimitDistance=0.0, vEgo=move * 100)
    self.cs._update_blended_navi_camera(self.cp, ret, camera)
    self.cs._update_blended_navi_bumps(self.cp, ret)
    self.cs.update_speed_limit(ret, camera, False)
    return ret


PREVIEWS = (CAMERA_30_AT_1048, CAMERA_30_AT_1529, CAMERA_50_AT_1899, CAMERA_60_AT_1181, BUMP_AT_393)
ADDRESS = {**dict.fromkeys((*PREVIEWS, CAMERA_30_AT_90, BUMP_AT_1022, CURVE_AT_393), PROLONG),
           **dict.fromkeys((RESTART, RESTART_2ND, SEGMENT_AT_171), SEGMENT)}


@pytest.mark.parametrize("frame, speed, camera", [(LIMIT_80, 80, 0), (NO_LIMIT, 0, 0), (WARNING_30, 30, 1), (WARNING_50, 50, 1), (BOOTING, 255, 1)])
def test_navi_hu_layout(frame, speed, camera):
  car = Car()
  car.step(frame)
  assert car.cp.vl["Navi_HU"]["SpeedLim_Nav_Clu"] == speed
  assert car.cp.vl["Navi_HU"]["SpeedLim_Nav_Cam"] == camera


@pytest.mark.parametrize("mode", [0, 1, 2, 3])
def test_previews_and_limits_alone_never_slow_down(mode):
  car = Car(mode)
  for frame in (LIMIT_80, *PREVIEWS, NO_LIMIT, BOOTING):
    ret = car.step(frame)
    assert ret.speedLimit == ret.speedLimitDistance == 0
    assert not ret.vehicleNaviActive


@pytest.mark.parametrize("mode", [1, 2])
def test_warning_uses_the_previewed_distance(mode):
  car = Car(mode)
  for frame in PREVIEWS:
    car.step(NO_LIMIT, frame)
  car.drive(NO_LIMIT, meters=849)
  ret = car.step(WARNING_30)  # 199 m before the first 30 km/h camera
  assert (ret.speedLimit, ret.speedLimitDistance) == (30, pytest.approx(199, abs=1))
  assert ret.vehicleNaviActive and ret.vehicleNaviSpeed == 30
  # The limit stays until the car's own warning ends, even past the previewed point.
  assert car.drive(WARNING_30, meters=220).speedLimitDistance == 1.0
  ret = car.step(NO_LIMIT)
  assert ret.speedLimit == ret.speedLimitDistance == 0
  # The next warning takes the next camera, not the passed one.
  car.drive(NO_LIMIT, meters=1300 - car.cs.totalDistance)
  assert car.step(WARNING_30).speedLimitDistance == pytest.approx(229, abs=1)
  car.drive(WARNING_30, meters=230)
  assert car.step(WARNING_50).speedLimitDistance == pytest.approx(1899 - 1530, abs=1)


@pytest.mark.parametrize("mode", [0, 1, 2, 3])
def test_warning_without_a_preview_uses_the_configured_distance(mode):
  car = Car(mode)
  car.step(NO_LIMIT, CAMERA_60_AT_1181)
  car.step(NO_LIMIT, CAMERA_50_AT_1899)  # same speed, but far beyond this warning
  ret = car.step(WARNING_50)
  assert ret.speedLimitDistance == pytest.approx(300, abs=1)
  assert not ret.vehicleNaviActive
  assert car.drive(WARNING_50, meters=100).speedLimitDistance == pytest.approx(200, abs=1)
  assert car.drive(WARNING_50, meters=250).speedLimitDistance == 1.0
  assert car.step(NO_LIMIT).speedLimitDistance == 0.0


@pytest.mark.parametrize("mode", [0, 3])
def test_exact_distance_needs_its_setting(mode):
  car = Car(mode)
  car.step(NO_LIMIT, CAMERA_30_AT_1048)
  car.drive(NO_LIMIT, meters=900)
  assert car.step(WARNING_30).speedLimitDistance == pytest.approx(180, abs=1)


def test_preview_arriving_during_a_warning_corrects_the_distance():
  car = Car()
  assert car.step(WARNING_30).speedLimitDistance == pytest.approx(180, abs=1)
  assert car.step(WARNING_30, CAMERA_30_AT_90).speedLimitDistance == pytest.approx(90, abs=1)


def test_silent_previews_keep_the_parser_valid():
  car = Car()
  for _ in range(300):
    car.step(NO_LIMIT)
  assert car.cp.can_valid


def test_bump_distance_ends_early_and_holds_to_the_previewed_point():
  car = Car()
  assert car.step(NO_LIMIT).speedBumpDistance == 0
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == 363  # 30 m early
  assert car.drive(NO_LIMIT, meters=200).speedBumpDistance == pytest.approx(163, abs=1)
  assert car.drive(NO_LIMIT, meters=170).speedBumpDistance == pytest.approx(2.1)
  assert car.drive(NO_LIMIT, meters=20).speedBumpDistance == pytest.approx(2.1)
  assert car.drive(NO_LIMIT, meters=5).speedBumpDistance == 0


@pytest.mark.parametrize("mode", [0, 2, 3])
def test_bumps_need_mode_1(mode):
  assert Car(mode).step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == 0


@pytest.mark.parametrize("frame", [CAMERA_30_AT_1048, CURVE_AT_393])
def test_only_bumps_give_a_bump_distance(frame):
  assert Car().step(NO_LIMIT, frame).speedBumpDistance == 0


def test_nearest_bump_first_and_a_repeat_moves_it():
  car = Car()
  car.step(NO_LIMIT, BUMP_AT_1022)
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == 363
  car.drive(NO_LIMIT, meters=10)
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == 363
  assert car.drive(NO_LIMIT, meters=394).speedBumpDistance == pytest.approx(1022 - 404 - 30, abs=1)


def test_restarted_road_ahead_drops_old_bumps_only():
  car = Car()
  car.step(NO_LIMIT, RESTART)
  car.step(NO_LIMIT, BUMP_AT_1022)
  car.drive(NO_LIMIT, meters=60)
  assert car.step(SEGMENT_AT_171).speedBumpDistance > 0  # the road ahead just grew
  assert car.drive(NO_LIMIT, meters=100).speedBumpDistance > 0
  assert car.step(NO_LIMIT, RESTART).speedBumpDistance == 0  # another road
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == 363
  car.drive(NO_LIMIT, meters=50)
  assert car.step(NO_LIMIT, RESTART_2ND).speedBumpDistance > 0  # still the same restart
