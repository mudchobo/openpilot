import math
from functools import partial
from types import SimpleNamespace as NS

import pytest

from openpilot.cereal import car, log
from opendbc.car import ACCELERATION_DUE_TO_GRAVITY
from opendbc.car.interfaces import CarInterfaceBase
from opendbc.car.vehicle_model import VehicleModel
from openpilot.selfdrive.controls.lib import latcontrol_torque
from openpilot.selfdrive.controls.lib.latcontrol_torque import LatControlTorque

LAT_ACCEL_FACTOR = 2.26
FRICTION = 0.1


def make_controller(monkeypatch, custom=0):
  settings = {'LateralTorqueCustom': custom, 'LateralTorqueAccelFactor': 2260, 'LateralTorqueFriction': 100,
              'LateralTorqueKpV': 100, 'LateralTorqueKiV': 10, 'LateralTorqueKf': 100}
  monkeypatch.setattr(latcontrol_torque, 'Params', lambda: NS(get_int=lambda k: int(settings.get(k, 0)),
                                                              get_float=lambda k: float(settings.get(k, 0))))
  cp = car.CarParams.new_message(brand='hyundai', steerRatio=16., wheelbase=2.9, mass=2135, rotationalInertia=4211.,
                                 centerToFront=1.16, tireStiffnessFront=176779., tireStiffnessRear=186301.)
  torque = cp.lateralTuning.init('torque')
  torque.kp, torque.ki, torque.kf = 1.0, 0.1, 1.0
  torque.latAccelFactor, torque.friction, torque.useSteeringAngle = LAT_ACCEL_FACTOR, FRICTION, True
  cp = cp.as_reader()
  ci = NS(use_nnff=False, use_nnff_lite=False,
          torque_from_lateral_accel=lambda: partial(CarInterfaceBase.torque_from_lateral_accel_linear, None))
  return LatControlTorque(cp, ci), VehicleModel(cp)


def run(controller, vm, roll, curvature=0.0, frames=1):
  # Hold the wheel where the car already follows the request, so the feedback terms are zero.
  angle = math.degrees(vm.get_steer_from_curvature(-curvature, 20.0, roll))
  cs = car.CarState.new_message(vEgo=20.0, steeringAngleDeg=angle)
  params = log.LiveParametersData.new_message(roll=roll)
  for _ in range(frames):
    torque, _, state = controller.update(True, cs, vm, params, False, curvature, car.CarControl.new_message(), False)
  return torque, state


@pytest.mark.parametrize('offset', [-0.14, 0.0, 0.14])
@pytest.mark.parametrize('roll', [-0.02, 0.0, 0.03])
def test_learned_offset_is_subtracted_from_feedforward(monkeypatch, offset, roll):
  base, vm = make_controller(monkeypatch)
  learned, _ = make_controller(monkeypatch)
  base.update_live_torque_params(LAT_ACCEL_FACTOR, 0.0, FRICTION)
  learned.update_live_torque_params(LAT_ACCEL_FACTOR, offset, FRICTION)
  _, without = run(base, vm, roll)
  _, with_offset = run(learned, vm, roll)
  assert with_offset.f - without.f == pytest.approx(-offset / LAT_ACCEL_FACTOR, abs=1e-6)
  # only the feedforward changes, never the feedback
  assert with_offset.p == pytest.approx(without.p, abs=1e-6)


def test_offset_cancels_device_roll_misalignment(monkeypatch):
  # A device mounted 1 deg off reads a flat road as banked. torqued learns the opposite lateral accel.
  roll = 0.0175
  uncorrected, vm = make_controller(monkeypatch)
  corrected, _ = make_controller(monkeypatch)
  corrected.update_live_torque_params(LAT_ACCEL_FACTOR, -roll * ACCELERATION_DUE_TO_GRAVITY, FRICTION)
  torque_before, _ = run(uncorrected, vm, roll)
  torque_after, _ = run(corrected, vm, roll)
  assert torque_before == pytest.approx(roll * ACCELERATION_DUE_TO_GRAVITY / LAT_ACCEL_FACTOR, abs=1e-3)  # + = left
  assert torque_after == pytest.approx(0.0, abs=1e-3)


def test_manual_torque_tuning_keeps_ignoring_the_learned_offset(monkeypatch):
  controller, vm = make_controller(monkeypatch, custom=1)
  controller.update_live_torque_params(LAT_ACCEL_FACTOR, -0.14, FRICTION)
  run(controller, vm, 0.0, frames=20)
  assert controller.torque_params.latAccelOffset == 0.0
