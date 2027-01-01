"""
Slowdown for the speed cameras the car's own navigation warns of (carStateSP.naviCameraLimit / naviCameraDistance).

Independent of Speed Limit Assist: no confirmation, and it acts only while the navigation warns. The target speed falls
along a constant deceleration to the camera's limit and is given up when the warning ends, which brings the set speed
back. The limit is held on the same scale as the set speed, so the cluster shows it at the camera.
"""
import math

from openpilot.cereal import messaging
from openpilot.common.params import Params
from openpilot.common.realtime import DT_MDL
from openpilot.selfdrive.car.cruise import V_CRUISE_UNSET
from openpilot.sunnypilot import PARAMS_UPDATE_PERIOD

DECEL = 0.6  # m/s^2, planned towards the camera
ACCEL_MIN = -1.0  # m/s^2, when the warning leaves less room than that, or to catch up
# reach the limit this far ahead of the camera: the cruise law settles on it, and previews are up to about 20 m long
MARGIN_TIME = 2.0  # s
MARGIN_DISTANCE = 10.  # m


class NaviCameraControl:
  def __init__(self, CP):
    self.params = Params()
    self.available = CP.openpilotLongitudinalControl
    self.enabled = False
    self.frame = 0
    self.output_v_target = float(V_CRUISE_UNSET)

  def update(self, sm: messaging.SubMaster, long_enabled: bool, long_override: bool, cluster_ratio: float) -> float:
    if self.frame % int(PARAMS_UPDATE_PERIOD / DT_MDL) == 0:
      self.enabled = self.available and self.params.get_bool("HyundaiNaviCameraSlowdown")
    self.frame += 1

    limit = sm['carStateSP'].naviCameraLimit * cluster_ratio
    if self.enabled and long_enabled and not long_override and limit > 0.:
      distance = max(sm['carStateSP'].naviCameraDistance - limit * MARGIN_TIME - MARGIN_DISTANCE, 0.)
      self.output_v_target = math.sqrt(limit ** 2 + 2. * DECEL * distance)
    else:
      self.output_v_target = float(V_CRUISE_UNSET)

    return self.output_v_target
