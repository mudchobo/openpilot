from openpilot.cereal import custom, log
from opendbc.car.hyundai.interface import CarInterface
from opendbc.car.hyundai.values import CAR
from opendbc.car.structs import car
from openpilot.common.constants import CV
from openpilot.common.params import Params
from openpilot.common.realtime import DT_MDL
from openpilot.common.test import OpenpilotTestCase
from openpilot.selfdrive.car.cruise import V_CRUISE_UNSET
from openpilot.selfdrive.controls.lib.longcontrol import LongCtrlState
from openpilot.selfdrive.controls.lib.longitudinal_planner import A_CRUISE_MIN, LongitudinalPlanner
from openpilot.selfdrive.modeld.constants import ModelConstants
from openpilot.sunnypilot.selfdrive.controls.lib.navi_camera_control import ACCEL_MIN

PlanSource = custom.LongitudinalPlanSP.LongitudinalPlanSource
LEAD_M_PER_KPH = 5.9  # shortest usual distance from the start of a warning to its camera


class TestNaviCameraControl(OpenpilotTestCase):
  def setup_method(self):
    self.params = Params()
    self.params.put_bool("HyundaiNaviCameraSlowdown", True, block=True)

  def planner(self, v_ego, alpha_long=True):
    platform, fingerprint = CAR.HYUNDAI_PALISADE_2023, {bus: {} for bus in range(8)}
    CP = CarInterface.get_params(platform, fingerprint, [], alpha_long, False, False)
    CP_SP = CarInterface.get_params_sp(CP, platform, fingerprint, [], alpha_long, False, False)
    assert CP.openpilotLongitudinalControl == alpha_long
    return LongitudinalPlanner(CP, CP_SP, init_v=v_ego)

  @staticmethod
  def messages(v_ego, v_cruise_kph, limit_kph=0, distance=0., cluster_ratio=1., enabled=True, override=False):
    model = log.ModelDataV2()
    model.orientationRate.z = [1e-4] * len(ModelConstants.T_IDXS)  # practically straight
    model.velocity.x = [v_ego] * len(ModelConstants.T_IDXS)
    for lead in model.init('leadsV3', len(ModelConstants.LEAD_T_OFFSETS)):
      for field in ('t', 'x', 'v', 'a'):
        setattr(lead, field, [0.] * len(ModelConstants.LEAD_T_IDXS))
    model.action.desiredAcceleration = 2.0  # never the limiting candidate
    return {
      'radarState': log.RadarState(),
      'modelV2': model,
      'carState': car.CarState(vEgo=v_ego, vEgoCluster=v_ego / cluster_ratio, vCruise=v_cruise_kph, vCruiseCluster=v_cruise_kph),
      'controlsState': log.ControlsState(longControlState=LongCtrlState.pid),
      'selfdriveState': log.SelfdriveState(enabled=True),
      'vehicleParameters': log.VehicleParameters(),
      'carControl': car.CarControl(enabled=enabled, cruiseControl={'override': override}),
      'carStateSP': custom.CarStateSP(naviCameraLimit=limit_kph * CV.KPH_TO_MS, naviCameraDistance=distance),
      'liveMapDataSP': custom.LiveMapDataSP(),
      'gpsLocation': log.GpsLocationData(),
    }

  def drive(self, start_kph, limit_kph, lead=None, after=15., cluster_ratio=1.):
    """Warning at 0 m, camera at `lead` m, warning over behind it. Returns [(position, speed in km/h, accel, source)]."""
    lead = limit_kph * LEAD_M_PER_KPH if lead is None else lead
    v, x, past, rows = start_kph * CV.KPH_TO_MS, 0., 0., []
    planner = self.planner(v)
    for _ in range(40):  # settle on the set speed
      planner.update(self.messages(v, start_kph / cluster_ratio, cluster_ratio=cluster_ratio))
    while past < after:
      warning = x < lead
      past += 0. if warning else DT_MDL
      planner.update(self.messages(v, start_kph / cluster_ratio, limit_kph if warning else 0, max(lead - x, 0.), cluster_ratio))
      v = max(v + float(planner.output_a_target) * DT_MDL, 0.)
      x += v * DT_MDL
      rows.append((x - lead, v * CV.MS_TO_KPH, planner.output_a_target, planner.source))
    return rows

  def test_slows_to_the_limit_and_returns(self):
    for start, limit in ((50, 30), (60, 30), (70, 50), (80, 50), (80, 60), (110, 80), (120, 100)):
      with self.subTest(start=start, limit=limit):
        rows = self.drive(start, limit)
        at_camera = [r for r in rows if r[0] < 0.][-1]
        self.assertLess(at_camera[1], limit + 1.)
        self.assertGreater(at_camera[1], limit - 2.)
        self.assertEqual(at_camera[3], PlanSource.naviCamera)
        self.assertGreaterEqual(min(r[2] for r in rows), ACCEL_MIN - 1e-3)
        self.assertGreater(rows[-1][1], start - 3.)
        self.assertEqual(rows[-1][3], PlanSource.cruise)

  def test_no_slowdown_earlier_than_needed(self):
    rows = self.drive(60, 50)
    self.assertGreater(min(r[1] for r in rows if r[0] < -150.), 59.)

  def test_unknown_distance_slows_at_once(self):
    planner = self.planner(20.)
    planner.update(self.messages(20., 72, 30, 0.))
    self.assertAlmostEqual(planner.output_v_target, 30 * CV.KPH_TO_MS, places=4)

  def test_limit_is_held_on_the_cluster(self):
    rows = self.drive(76, 50, cluster_ratio=0.95)
    at_camera = [r for r in rows if r[0] < 0.][-1]
    self.assertAlmostEqual(at_camera[1] / 0.95, 50, delta=1.)

  def test_set_speed_below_the_limit_is_kept(self):
    planner = self.planner(40 * CV.KPH_TO_MS)
    planner.update(self.messages(40 * CV.KPH_TO_MS, 40, 50, 100.))
    self.assertEqual(planner.source, PlanSource.cruise)
    self.assertEqual(planner.get_cruise_accel_min(A_CRUISE_MIN), A_CRUISE_MIN)

  def test_inactive(self):
    v = 60 * CV.KPH_TO_MS
    for kwargs in ({'enabled': False}, {'override': True}, {'limit_kph': 0}):
      with self.subTest(**kwargs):
        planner = self.planner(v)
        planner.update(self.messages(v, 60, **{'limit_kph': 30, 'distance': 50., **kwargs}))
        self.assertEqual(planner.navi_camera.output_v_target, V_CRUISE_UNSET)
        self.assertEqual(planner.source, PlanSource.cruise)

  def test_toggle_off_and_stock_longitudinal(self):
    v = 60 * CV.KPH_TO_MS
    planner = self.planner(v, alpha_long=False)
    planner.update(self.messages(v, 60, 30, 50.))
    self.assertEqual(planner.navi_camera.output_v_target, V_CRUISE_UNSET)

    self.params.put_bool("HyundaiNaviCameraSlowdown", False, block=True)
    planner = self.planner(v)
    planner.update(self.messages(v, 60, 30, 50.))
    self.assertEqual(planner.navi_camera.output_v_target, V_CRUISE_UNSET)
