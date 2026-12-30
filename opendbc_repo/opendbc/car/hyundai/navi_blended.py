"""Stock-navigation speed cameras, bumps and route turns on CAN/CAN FD blended HDA II cars (Palisade / Telluride 2023-24).

Four E-CAN messages carry them, all decoded from recorded drives:

  0x544 Navi_HU        speed limit, plus SpeedLim_Nav_Cam while a camera warning is active. The warning starts
                       about 200 m (30 km/h) or 300-375 m (50/60 km/h) before the camera and ends at it.
  0x40C NAVI_PROLONG   camera and speed bump previews up to 2 km ahead with their distance. Same value coding as
                       the CAN FD cars' 0x4BE, but the path index is always 0 and the counter sits after the
                       profile type.
  0x40A NAVI_SEGMENT   road ahead in pieces, and whether a guidance route is set. It restarts at offset 0 when the car
                       leaves the road the navigation expected; what still lies ahead is then previewed again.
  0x40D NAVI_STUB      junctions ahead with their turn angle, for the road the navigation expects the car to take.

A preview also arrives for cameras on roads the car does not take, and those never raise a warning. So only the
warning may slow the car down; a preview just tells how far away the camera of the current warning is.

Speed bumps have no warning. Their previews count until the road ahead restarts: that removed 34 of the 39 recorded
previews the car passed without a jolt, and kept one for 57 of the 67 places where it did jolt.

Turns count only while a guidance route is set. In the recorded drives the car then took 134 of the 145 turns announced
150 m ahead; the other 11 were mostly places where the driver left the route. Slight turns, forks, exits, U-turns and
roundabouts are not told apart by these messages, and some turns are not announced at all.
"""
import math

from opendbc.car.hyundai.navi_speedcam import KIND_BOX, WARNING_LEAD_M_PER_KPH, decode_camera_profile

PROLONG_MSG = "NAVI_PROLONG"
SEGMENT_MSG = "NAVI_SEGMENT"
STUB_MSG = "NAVI_STUB"
PROFILE_TYPE_CAMERA = 16

# Previews read longer than the distance the car then measures. Each scale is the one that best fits the recorded
# warning ends and jolts (PROLONG) or turns (STUB): unscaled, they came 33-40 m and 56 m early at 1300-2000 m.
PROLONG_SCALE = 0.985
STUB_SCALE = 0.967

# Farthest warning start seen is 7.7 m per km/h of the camera limit.
MATCH_LEAD_M_PER_KPH = WARNING_LEAD_M_PER_KPH * 1.35
MATCH_BEHIND_M = 30.0
MERGE_M = 20.0
KEEP_BEHIND_M = 100.0
MAX_PREVIEWS = 32

KIND_BUMP = 6
# The jolt came up to 40 m before the previewed point, and up to 10 m after it.
BUMP_EARLY_M = 30.0
# A restart sends several offset-0 pieces within 1.5 s, with the new previews in between.
RESTART_GAP_NS = 2_000_000_000

ROUTE_SET = 1  # 0: no guidance route, 2: calculating one
STUB_ON_ROUTE = 0xA8
TURN_MIN_DEG, TURN_MAX_DEG = 45.0, 135.0
TURN_MAX_M = 2000.0
TURN_MERGE_M = 15.0
# Two sharp turns this close, together near a half circle, are one compound junction or a U-turn.
COMPOUND_M, COMPOUND_DEG = 60.0, 135.0
# Neighboring junctions arrive within about half a second; wait for them before announcing a turn.
TURN_CONFIRM_NS = 1_000_000_000
TURN_HOLD_M, TURN_HOLD_NS = 35.0, 8_000_000_000


def register_blended_navi(cp):
  # Event driven: silence is normal and must not make the parser invalid.
  cp._add_message(PROLONG_MSG, math.nan)
  cp._add_message(SEGMENT_MSG, math.nan)
  cp._add_message(STUB_MSG, math.nan)
  return cp


class RoadRestart:
  def __init__(self):
    self.timestamp = 0

  def update(self, cp):
    """True once when the road ahead starts over, which voids everything previewed for the old one."""
    if 0 not in cp.vl_all[SEGMENT_MSG]["SEGMENT_OFFSET"]:
      return False
    previous, self.timestamp = self.timestamp, cp.ts_nanos[SEGMENT_MSG]["SEGMENT_OFFSET"]
    return self.timestamp - previous > RESTART_GAP_NS


class BlendedNaviCamera:
  def __init__(self):
    self.previews: list[tuple[float, int]] = []  # (target odometer, speed), nearest first
    self.received = False
    self.timestamp = 0
    self.reset_warning()

  def reset_warning(self):
    self.warning_speed = 0
    self.warning_end = 0.0  # odometer limit for cameras that can belong to this warning
    self.target: float | None = None

  def update_previews(self, cp, odometer):
    timestamp = cp.ts_nanos[PROLONG_MSG]["PROLONG_VALUE"]
    if timestamp <= self.timestamp:
      return
    self.timestamp = timestamp
    self.received = True
    msg = cp.vl[PROLONG_MSG]
    if int(msg["PROLONG_PROFILE_TYPE"]) != PROFILE_TYPE_CAMERA:
      return
    camera = decode_camera_profile(int(msg["PROLONG_VALUE"]), int(msg["PROLONG_OFFSET"]))
    if camera is None or camera[0] > KIND_BOX:  # mobile enforcement zones have no single camera position
      return
    target, speed = odometer + int(msg["PROLONG_OFFSET"]) * PROLONG_SCALE, camera[1]
    self.previews = [p for p in self.previews if p[0] > odometer - KEEP_BEHIND_M and
                     not (p[1] == speed and abs(p[0] - target) < MERGE_M)]
    self.previews = sorted([*self.previews, (target, speed)])[:MAX_PREVIEWS]

  def update_warning(self, speed, odometer):
    """Return the odometer position of the warned camera, or None when no preview belongs to the warning."""
    if speed <= 0:
      self.reset_warning()
      return None
    if speed != self.warning_speed:
      self.reset_warning()
      self.warning_speed = speed
      self.warning_end = odometer + speed * MATCH_LEAD_M_PER_KPH
    if self.target is None:
      self.target = next((target for target, limit in self.previews
                          if limit == speed and odometer - MATCH_BEHIND_M <= target <= self.warning_end), None)
    return self.target


class BlendedNaviBumps:
  def __init__(self):
    self.targets: list[float] = []  # odometer positions, nearest first
    self.timestamp = 0
    self.restart = RoadRestart()

  def update(self, cp, odometer):
    if self.restart.update(cp):
      self.targets = []

    self.targets = [target for target in self.targets if target > odometer]
    timestamp = cp.ts_nanos[PROLONG_MSG]["PROLONG_VALUE"]
    if timestamp <= self.timestamp:
      return
    self.timestamp = timestamp
    msg = cp.vl[PROLONG_MSG]
    if int(msg["PROLONG_PROFILE_TYPE"]) != PROFILE_TYPE_CAMERA or int(msg["PROLONG_VALUE"]) & 0xF != KIND_BUMP:
      return
    target = odometer + int(msg["PROLONG_OFFSET"]) * PROLONG_SCALE
    self.targets = sorted([*(t for t in self.targets if abs(t - target) >= MERGE_M), target])[:MAX_PREVIEWS]

  def distance(self, odometer, end_distance):
    """Distance to slow down for, or 0. Early by BUMP_EARLY_M, then held until the previewed point."""
    if not self.targets or self.targets[0] - odometer <= end_distance:
      return 0.0
    return max(self.targets[0] - odometer - BUMP_EARLY_M, end_distance + 0.1)


class BlendedNaviTurns:
  """Route turns for the existing turn control: a side and a distance, not a steering angle."""

  def __init__(self):
    self.points: list[dict] = []  # nearest first
    self.route_set = False
    self.restart = RoadRestart()

  def update(self, cp, odometer):
    """Return (1 left / 2 right, distance to the turn) or None. The distance runs on to -TURN_HOLD_M after it."""
    now = cp._last_update_nanos
    if self.restart.update(cp):
      self.points = []
    for state in cp.vl_all[SEGMENT_MSG]["SEGMENT_ROUTE_STATE"]:
      self.route_set = state == ROUTE_SET
      if not self.route_set:
        self.points = []

    if self.route_set:
      stubs = cp.vl_all[STUB_MSG]
      for branch, offset, angle in zip(stubs["STUB_BRANCH_TYPE"], stubs["STUB_OFFSET"], stubs["STUB_TURN_ANGLE"], strict=True):
        if branch == STUB_ON_ROUTE and 0 < offset <= TURN_MAX_M and TURN_MIN_DEG <= abs(angle) <= TURN_MAX_DEG:
          self._add(odometer + offset * STUB_SCALE, angle, now)

    for point in self.points:
      if point["passed"] is None and point["target"] <= odometer:
        point["passed"] = now
    self.points = [p for p in self.points if p["target"] > odometer - TURN_HOLD_M and
                   (p["passed"] is None or now - p["passed"] < TURN_HOLD_NS)]
    if not self.points:
      return None
    point = self.points[0]
    if point["side"] == 0 or now - point["created"] < TURN_CONFIRM_NS:
      return None
    return point["side"], point["target"] - odometer

  def _add(self, target, angle, now):
    side = 1 if angle < 0 else 2
    near = next((p for p in self.points if abs(p["target"] - target) < TURN_MERGE_M), None)
    if near is not None:  # every junction is sent three times
      if near["side"] != side:
        near["side"] = 0
      return
    point = {"target": target, "angle": angle, "side": side, "created": now, "passed": None}
    for other in self.points:
      if abs(other["target"] - target) < COMPOUND_M and abs(other["angle"] + angle) > COMPOUND_DEG:
        other["side"] = point["side"] = 0
    self.points = sorted([*self.points, point], key=lambda p: p["target"])[:MAX_PREVIEWS]
