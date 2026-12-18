"""Stock-navigation speed cameras, bumps and turns on the blended Palisade, with frames copied from recorded drives."""
from types import SimpleNamespace as NS

import pytest

from opendbc.can import CANParser
from opendbc.car.hyundai.carstate import CarState
from opendbc.car.hyundai.navi_blended import (PROLONG_SCALE, STUB_SCALE, BlendedNaviBumps, BlendedNaviCamera, BlendedNaviTurns,
                                              register_blended_navi)

DBC = "hyundai_palisade_2023_generated"
E_CAN = 1
NAVI_HU, SEGMENT, PROLONG, STUB = 0x544, 0x40A, 0x40C, 0x40D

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
RECALCULATING = bytes.fromhex("0000800541300000")
LIMIT_80 = bytes.fromhex("5010d12c00000000")
NO_LIMIT = bytes.fromhex("0010d02c00000000")
WARNING_30 = bytes.fromhex("1e10d04c00000000")
WARNING_50 = bytes.fromhex("3210d04c00000000")
BUMP_393 = 393 * PROLONG_SCALE
BOOTING = b"\xff" * 4 + b"\x00" * 4


class Car:
  def __init__(self, mode=1, distance_time=6.0):
    self.cp = register_blended_navi(CANParser(DBC, [("Navi_HU", 5)], E_CAN))
    self.t = 0
    self.cs = object.__new__(CarState)
    self.cs.__dict__.update(
      blended_navi_camera=BlendedNaviCamera(), blended_navi_bumps=BlendedNaviBumps(), blended_navi_turns=BlendedNaviTurns(),
      speedcamBumpEndDistance=2.0,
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
    self.cp.update([(self.t, [(f[0], f[1], E_CAN) if isinstance(f, tuple) else (ADDRESS.get(f, NAVI_HU), f, E_CAN) for f in frames])])
    navi = self.cp.vl["Navi_HU"]
    camera = navi["SpeedLim_Nav_Cam"] == 1
    ret = NS(speedLimit=navi["SpeedLim_Nav_Clu"] if navi["SpeedLim_Nav_Clu"] < 255 and camera else 0, speedLimitDistance=0.0, vEgo=move * 100)
    self.cs._update_blended_navi_camera(self.cp, ret, camera)
    self.cs._update_blended_navi_bumps(self.cp, ret)
    self.cs._update_blended_navi_turn(self.cp, ret)
    self.cs.update_speed_limit(ret, camera, False)
    return ret


PREVIEWS = (CAMERA_30_AT_1048, CAMERA_30_AT_1529, CAMERA_50_AT_1899, CAMERA_60_AT_1181, BUMP_AT_393)
ADDRESS = {**dict.fromkeys((*PREVIEWS, CAMERA_30_AT_90, BUMP_AT_1022, CURVE_AT_393), PROLONG),
           **dict.fromkeys((RESTART, RESTART_2ND, SEGMENT_AT_171, RECALCULATING), SEGMENT)}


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
  ret = car.step(WARNING_30)  # before the first 30 km/h camera
  assert (ret.speedLimit, ret.speedLimitDistance) == (30, pytest.approx(1048 * PROLONG_SCALE - 849, abs=1))
  assert ret.vehicleNaviActive and ret.vehicleNaviSpeed == 30
  # The limit stays until the car's own warning ends, even past the previewed point.
  assert car.drive(WARNING_30, meters=220).speedLimitDistance == 1.0
  ret = car.step(NO_LIMIT)
  assert ret.speedLimit == ret.speedLimitDistance == 0
  # The next warning takes the next camera, not the passed one.
  car.drive(NO_LIMIT, meters=1300 - car.cs.totalDistance)
  assert car.step(WARNING_30).speedLimitDistance == pytest.approx(1529 * PROLONG_SCALE - 1300, abs=1)
  car.drive(WARNING_30, meters=230)
  assert car.step(WARNING_50).speedLimitDistance == pytest.approx(1899 * PROLONG_SCALE - 1530, abs=1)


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
  assert car.step(WARNING_30, CAMERA_30_AT_90).speedLimitDistance == pytest.approx(90 * PROLONG_SCALE, abs=1)


def test_silent_previews_keep_the_parser_valid():
  car = Car()
  for _ in range(300):
    car.step(NO_LIMIT)
  assert car.cp.can_valid


def test_bump_distance_ends_early_and_holds_to_the_previewed_point():
  car = Car()
  assert car.step(NO_LIMIT).speedBumpDistance == 0
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == pytest.approx(BUMP_393 - 30)  # 30 m early
  assert car.drive(NO_LIMIT, meters=200).speedBumpDistance == pytest.approx(BUMP_393 - 230, abs=1)
  assert car.drive(NO_LIMIT, meters=170).speedBumpDistance == pytest.approx(2.1)
  assert car.drive(NO_LIMIT, meters=15).speedBumpDistance == pytest.approx(2.1)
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
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == pytest.approx(BUMP_393 - 30, abs=0.6)
  car.drive(NO_LIMIT, meters=10)
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == pytest.approx(BUMP_393 - 30, abs=0.6)
  assert car.drive(NO_LIMIT, meters=394).speedBumpDistance == pytest.approx(1022 * PROLONG_SCALE - 404 - 30, abs=1)


def test_restarted_road_ahead_drops_old_bumps_only():
  car = Car()
  car.step(NO_LIMIT, RESTART)
  car.step(NO_LIMIT, BUMP_AT_1022)
  car.drive(NO_LIMIT, meters=60)
  assert car.step(SEGMENT_AT_171).speedBumpDistance > 0  # the road ahead just grew
  assert car.drive(NO_LIMIT, meters=100).speedBumpDistance > 0
  assert car.step(NO_LIMIT, RESTART).speedBumpDistance == 0  # another road
  assert car.step(NO_LIMIT, BUMP_AT_393).speedBumpDistance == pytest.approx(BUMP_393 - 30, abs=0.6)
  car.drive(NO_LIMIT, meters=50)
  assert car.step(NO_LIMIT, RESTART_2ND).speedBumpDistance > 0  # still the same restart


def stub(offset, degrees, branch=0xA8):
  """A junction ahead; layout from the recorded 6e0000a805004102 (0 degrees) and 020100a805181400 (34 degrees)."""
  return STUB, (offset | branch << 24 | 5 << 32 | (round(degrees / 1.40625) & 0xFF) << 40).to_bytes(8, "little")


def on_route(*frames):
  car = Car()
  car.step(NO_LIMIT, RESTART_2ND)
  for frame in frames:
    ret = car.step(NO_LIMIT, frame)
  assert ret.vehicleNaviTurnInfo == -1  # the neighboring junctions may still be coming
  return car


def after_a_second(car):
  for _ in range(100):
    ret = car.step(NO_LIMIT)
  return ret


@pytest.mark.parametrize("frame, offset, angle", [("6e0000a805004102", 110, 0), ("020100a805181400", 258, 33.75)])
def test_stub_layout(frame, offset, angle):
  car = Car()
  car.step((STUB, bytes.fromhex(frame)))
  assert dict(car.cp.vl["NAVI_STUB"]) == {"STUB_OFFSET": offset, "STUB_BRANCH_TYPE": 0xA8, "STUB_TURN_ANGLE": angle}


@pytest.mark.parametrize("degrees, side", [(-90, 1), (90, 2)])
def test_turn_side_and_distance(degrees, side):
  car = on_route(stub(400, degrees))
  ret = after_a_second(car)
  assert (ret.vehicleNaviTurnSource, ret.vehicleNaviTurnInfo) == (2, side)
  assert ret.vehicleNaviTurnDistance == pytest.approx(400 * STUB_SCALE)
  assert car.drive(NO_LIMIT, meters=300).vehicleNaviTurnDistance == pytest.approx(400 * STUB_SCALE - 300, abs=1)
  # Held through the junction, then gone.
  assert car.drive(NO_LIMIT, meters=110).vehicleNaviTurnDistance == pytest.approx(400 * STUB_SCALE - 410, abs=1)
  assert car.drive(NO_LIMIT, meters=20).vehicleNaviTurnInfo == -1


def test_turn_passed_while_waiting_is_dropped():
  car = on_route(stub(50, 90))
  after_a_second(car)
  assert car.drive(NO_LIMIT, meters=60).vehicleNaviTurnInfo == 2
  for _ in range(8):
    ret = after_a_second(car)
  assert ret.vehicleNaviTurnInfo == -1


@pytest.mark.parametrize("frame", [stub(400, 34), stub(400, -40), stub(400, 170), stub(0, 90), stub(2100, 90),
                                   stub(400, 90, branch=0x48), stub(400, 90, branch=0)])
def test_other_junctions_are_not_turns(frame):
  assert after_a_second(on_route(frame)).vehicleNaviTurnInfo == -1


@pytest.mark.parametrize("segment", [None, RESTART, RECALCULATING])
def test_turns_need_a_guidance_route(segment):
  car = Car()
  if segment:
    car.step(NO_LIMIT, segment)
  car.step(NO_LIMIT, stub(400, 90))
  ret = after_a_second(car)
  assert (ret.vehicleNaviTurnSource, ret.vehicleNaviTurnInfo, ret.vehicleNaviTurnDistance) == (2, -1, 0.0)


@pytest.mark.parametrize("segment", [RESTART, RESTART_2ND, RECALCULATING])
def test_a_new_route_or_road_drops_the_turn(segment):
  car = on_route(stub(400, 90))
  car.drive(NO_LIMIT, meters=100)
  after_a_second(car)
  assert after_a_second(car).vehicleNaviTurnInfo == 2
  assert car.step(NO_LIMIT, segment).vehicleNaviTurnInfo == -1
  assert after_a_second(car).vehicleNaviTurnInfo == -1


def test_restart_hidden_behind_a_later_piece_still_counts():
  car = on_route(stub(400, 90))
  car.drive(NO_LIMIT, meters=150)
  assert car.step(NO_LIMIT, SEGMENT_AT_171).vehicleNaviTurnInfo == -1  # this recorded piece carries no route
  car = on_route(stub(400, 90))
  car.drive(NO_LIMIT, meters=150)
  route_at_171 = (SEGMENT, bytes.fromhex("ab00400531500000"))
  assert car.step(NO_LIMIT, route_at_171).vehicleNaviTurnInfo == 2
  assert car.step(NO_LIMIT, RESTART_2ND, route_at_171).vehicleNaviTurnInfo == -1


def test_compound_junctions_are_left_to_the_driver():
  assert after_a_second(on_route(stub(400, 90), stub(430, 90))).vehicleNaviTurnInfo == -1  # U-turn
  assert after_a_second(on_route(stub(400, 90), stub(403, -90))).vehicleNaviTurnInfo == -1  # contradiction
  assert after_a_second(on_route(stub(430, -90), stub(400, 90))).vehicleNaviTurnInfo == 2  # right, then left


def test_repeats_do_not_move_the_turn_and_the_nearest_comes_first():
  car = on_route(stub(900, -90), stub(400, 90))
  car.drive(NO_LIMIT, meters=5)
  car.step(NO_LIMIT, stub(400, 90))
  after_a_second(car)
  assert car.step(NO_LIMIT).vehicleNaviTurnDistance == pytest.approx(400 * STUB_SCALE - 5, abs=0.6)
  assert car.drive(NO_LIMIT, meters=430).vehicleNaviTurnInfo == 1


@pytest.mark.parametrize("mode", [0, 1, 2, 3])
def test_turns_do_not_depend_on_the_camera_setting(mode):
  car = Car(mode)
  car.step(NO_LIMIT, RESTART_2ND)
  car.step(NO_LIMIT, stub(400, 90))
  assert after_a_second(car).vehicleNaviTurnInfo == 2
