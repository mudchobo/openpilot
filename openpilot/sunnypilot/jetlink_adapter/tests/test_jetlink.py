"""
Jetlink against this fork: jetlink tests its own side against a fake and
installs no openpilot, so what it relies on here is pinned here, where a
sunnypilot sync that moves it fails. Parts follow zoompilot's tests
(Copyright (c) 2026-, Zeph Leggett, MIT License).
"""
import ast
import os
import sys
import threading
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

# jetlink from this checkout's jetlink_repo, as the device gets it through the
# link launch_chffrplus.sh makes
ROOT = Path(__file__).resolve().parents[4]
JETLINK_REPO = str(ROOT / 'jetlink_repo')
if JETLINK_REPO not in sys.path:
  sys.path.insert(0, JETLINK_REPO)

import jetlink.openpilot as jl
from jetlink.openpilot.events import Flags
from jetlink.openpilot.hooks import Hooks
from jetlink.openpilot.joining import JoiningModelState
from jetlink.openpilot.interface import OwnerConfig, load_adapter
from jetlink.openpilot.testing import check_adapter, check_fallback, check_seam
from jetlink.openpilot.warp import prepare_reset

from openpilot.cereal import custom, log
from openpilot.common.params import Params
from openpilot.common.test import OpenpilotTestCase
from openpilot.sunnypilot import jetlink_adapter

OPENPILOT = ROOT / 'openpilot'
MODELDS = (OPENPILOT / 'selfdrive' / 'modeld' / 'modeld.py', OPENPILOT / 'sunnypilot' / 'modeld_v2' / 'modeld.py')
# what the resident owner must never import (zoompilot measured the owner at
# 10 MB on a comma, and 47.5 MB once it imported the world)
HEAVY = ('numpy', 'capnp', 'zmq', 'cereal', 'msgq', 'tinygrad', 'openpilot.cereal', 'openpilot.common.params',
         'openpilot.common.swaglog')


class TestAdapter(OpenpilotTestCase):
  def test_it_is_jetlinks_adapter_module(self):
    # every side of the interface, a top level of the standard library alone,
    # and an owner_config() that imports nothing heavy
    self.assertEqual(check_adapter(jetlink_adapter, heavy=HEAVY), [])

  def test_the_api_and_the_setting_are_jetlinks(self):
    self.assertEqual(jetlink_adapter.API, jl.API)
    self.assertEqual(jetlink_adapter.MODES, jl.MODES)

  def test_it_loads_as_the_owner_does(self):
    Adapter = jetlink_adapter._adapter_class()
    self.assertIsInstance(load_adapter(jetlink_adapter.__name__), Adapter)
    config = jetlink_adapter.owner_config()
    self.assertIsInstance(config, OwnerConfig)
    self.assertEqual(config.adapter, jetlink_adapter.__name__)
    self.assertEqual(config.keys, Adapter().keys)

  def test_its_params_are_declared(self):
    params = Params()
    for key in (*jetlink_adapter.KEYS, 'Offroad_JetlinkUnavailable'):
      self.assertTrue(params.check_key(key), key)

  def test_the_hooks_bind_with_this_checkout(self):
    jetlink_adapter._hooks = None
    try:
      self.assertIsInstance(jetlink_adapter.hooks(), Hooks)
    finally:
      jetlink_adapter._hooks = None

  def test_the_setting_is_read_as_a_file(self):
    params = Params()
    self.assertEqual(jetlink_adapter.link_mode(), 'off')
    self.assertFalse(jetlink_adapter.link_on())
    for index, mode in enumerate(jetlink_adapter.MODES):
      params.put('JetlinkLink', index, block=True)
      self.assertEqual(jetlink_adapter.link_mode(), mode)
      self.assertEqual(jetlink_adapter.link_on(), mode != 'off')
      self.assertEqual(jetlink_adapter.link_holds_port(), mode in ('usb', 'ios'))
    params.put('JetlinkLink', 9, block=True)
    self.assertEqual(jetlink_adapter.link_mode(), 'off')

  def test_a_host_on_the_port_is_no_chestnut_while_the_link_holds_it(self):
    with mock.patch('openpilot.common.hardware.usb.usb_host_connected', return_value=False):
      self.assertTrue(jetlink_adapter.chestnut_cable(True))
      Params().put('JetlinkLink', 1, block=True)
      self.assertFalse(jetlink_adapter.chestnut_cable(True))
      Params().put('JetlinkLink', 3, block=True)   # Wi-Fi leaves the port alone
      self.assertTrue(jetlink_adapter.chestnut_cable(True))

  def test_engaged_counts_mads(self):
    op = jetlink_adapter.adapter()

    def sm(enabled, mads):
      return {'carControl': SimpleNamespace(enabled=enabled), 'carControlSP': SimpleNamespace(mads=SimpleNamespace(enabled=mads))}
    self.assertFalse(op.engaged(sm(False, False)))
    self.assertTrue(op.engaged(sm(True, False)))
    self.assertTrue(op.engaged(sm(False, True)))


class TestFallback(OpenpilotTestCase):
  def test_the_fallback_answers_as_the_link_off(self):
    hooks = [name for name in jetlink_adapter.HOOK_NAMES if name != 'attach']
    self.assertEqual(check_fallback(jetlink_adapter._Off('jetlink is missing'), hooks, link_on=jetlink_adapter.link_on), [])

  def test_the_reason_is_only_for_someone_who_turned_the_link_on(self):
    off = jetlink_adapter._Off('jetlink is missing')
    self.assertIsNone(off.reason())
    Params().put('JetlinkLink', 1, block=True)
    self.assertEqual(off.reason(), 'jetlink is missing')

  def test_attach_hands_the_model_back(self):
    model = object()
    self.assertIs(jetlink_adapter._Off().attach(model, None, 1, 1), model)

  def test_a_missing_checkout_is_the_link_off(self):
    jetlink_adapter._hooks = None
    try:
      with mock.patch.dict(sys.modules, {'jetlink': None}):
        hooks = jetlink_adapter.hooks()
      self.assertIsInstance(hooks, jetlink_adapter._Off)
      self.assertTrue(jetlink_adapter.shutdown_step(True))
      self.assertFalse(jetlink_adapter.prepare(False))
      self.assertIsNone(jetlink_adapter.swap_events(0.01))
    finally:
      jetlink_adapter._hooks = None


def _main(src: str) -> ast.FunctionDef:
  return next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'main')


def _model_attributes(src: str) -> tuple[set[str], set[str]]:
  """What main() reads and writes on `model`, the model the loop runs, by any
  of the names it goes through both models under."""
  loads, stores = set(), set()
  for n in ast.walk(_main(src)):
    if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id in ('model', 'turn_model', 'm'):
      (stores if isinstance(n.ctx, ast.Store) else loads).add(n.attr)
  return loads, stores


class TestSeam(OpenpilotTestCase):
  def test_the_hooks_are_where_jetlink_needs_them(self):
    for path in MODELDS:
      with self.subTest(modeld=path.parent.name):
        self.assertEqual(check_seam(path), [])

  def test_the_joining_model_answers_every_read_and_takes_every_write(self):
    # a read the joining model cannot answer is an AttributeError on modeld's
    # frame thread: no driving model for the drive, on Jetlink devices only
    for path in MODELDS:
      with self.subTest(modeld=path.parent.name):
        loads, stores = _model_attributes(path.read_text())
        self.assertIn('run', loads)
        for name in stores:
          prop = getattr(JoiningModelState, name, None)
          self.assertTrue(isinstance(prop, property) and prop.fset is not None, f"{path.name} writes model.{name}")

        small = SimpleNamespace(**dict.fromkeys(loads, 0.0))
        stop = threading.Event()

        def connect(should_stop=None, stop=stop):
          stop.wait(5)
          raise ConnectionError("no link in this test")

        joining = JoiningModelState(small, connect, build=None, progress=mock.MagicMock(), log=mock.MagicMock())
        try:
          missing = [name for name in sorted(loads) if not _answers(joining, name)]
          self.assertEqual(missing, [], f"{path.name} reads {missing}")
        finally:
          stop.set()
          joining.close()


  def test_the_end_of_a_turn_clears_the_small_models_desire(self):
    # modeld_v2 calls clear_turn_desire() on the model it runs when a turn ends: without it
    # on the joining model that is an AttributeError once a drive is on the large one
    cleared = []
    small = SimpleNamespace(clear_turn_desire=lambda: cleared.append(True))
    stop = threading.Event()

    def connect(should_stop=None):
      stop.wait(5)
      raise ConnectionError("no link in this test")

    joining = JoiningModelState(small, connect, build=None, progress=mock.MagicMock(), log=mock.MagicMock())
    try:
      joining.clear_turn_desire()
      joining._active = SimpleNamespace()   # the large model drives, and has none
      joining.clear_turn_desire()
      self.assertEqual(len(cleared), 2)
    finally:
      joining._active = small
      stop.set()
      joining.close()


def _answers(model, name: str) -> bool:
  try:
    getattr(model, name)
  except AttributeError:
    return False
  return True


class TestActionFunction(unittest.TestCase):
  def setUp(self):
    self.action = jetlink_adapter._action_with_blendful(
      lambda *args: log.ModelDataV2.Action(desiredCurvature=0.01, desiredAcceleration=0.5), 0.3)

  def test_without_blendful_it_is_stock(self):
    self.assertAlmostEqual(self.action({}, None, 0., 0., 10.).desiredCurvature, 0.01)

  def test_blendful_corrects_above_the_lateral_speed(self):
    seen = []
    result = self.action({}, None, 0., 0., 10., lambda c: seen.append(c) or 0.002)
    self.assertEqual(len(seen), 1)
    self.assertAlmostEqual(seen[0], 0.01)
    self.assertAlmostEqual(result.desiredCurvature, 0.012)

  def test_blendful_is_ignored_at_a_standstill(self):
    self.assertAlmostEqual(self.action({}, None, 0., 0., 0.1, lambda c: 0.002).desiredCurvature, 0.01)

  def test_the_adapter_takes_modeld_v2s_callback(self):
    action = jetlink_adapter.adapter().action_function()
    self.assertEqual(action.__name__, 'action')


class TestSmallReset(unittest.TestCase):
  """Both halves of each swapped recurrent state pair are zeroed: the one the
  next frame reads is either, depending on how many frames ran. jetlink does it
  since v0.12.0, over the names this fork's two modelds keep their state under."""

  @classmethod
  def setUpClass(cls):
    # jetlink's reset is a TinyJit; a machine whose default tinygrad backend cannot
    # compile (no LLVM on a Mac: run with DEV=CPU:CLANG) skips rather than fails
    try:
      from tinygrad import Tensor, TinyJit
      probe = Tensor.ones(1).contiguous().realize()

      @TinyJit
      def clear():
        Tensor.realize(probe.assign(0))
      for _ in range(3):
        clear()
    except Exception as e:
      raise unittest.SkipTest(f"tinygrad cannot run a TinyJit here: {type(e).__name__}: {e}") from e

  def _keeper(self):
    from tinygrad import Tensor
    return SimpleNamespace(is_native=True, state_pairs={'h': 'next_h'},
                           input_queues={'h': Tensor.ones(4).contiguous().realize()},
                           outputs={'next_h': Tensor.ones(4).contiguous().realize()},
                           packed_input=np.ones(8, dtype=np.uint8))

  def _check(self, small, keeper):
    # as jetlink.openpilot.joining.join() asks for it
    reset = jetlink_adapter.adapter().small_reset(small) or prepare_reset(small)
    self.assertIsNotNone(reset)
    from tinygrad import Tensor
    for q in (keeper.input_queues['h'], keeper.outputs['next_h']):
      q.assign(Tensor(np.full(4, 7, dtype=np.float32))).realize()
    # one frame's swap, as the model's run leaves it
    keeper.input_queues['h'], keeper.outputs['next_h'] = keeper.outputs['next_h'], keeper.input_queues['h']
    keeper.packed_input.fill(3)
    small.prev_desire.fill(1)
    reset()
    self.assertEqual(keeper.input_queues['h'].numpy().tolist(), [0.] * 4)
    self.assertEqual(keeper.outputs['next_h'].numpy().tolist(), [0.] * 4)
    self.assertEqual(int(keeper.packed_input.sum()), 0)
    self.assertEqual(float(small.prev_desire.sum()), 0.)

  def test_modeld_v2_native_bundle(self):
    keeper = self._keeper()
    small = SimpleNamespace(adapter=keeper, prev_desire=np.ones(8, dtype=np.float32))
    self._check(small, keeper)

  def test_stock_modeld(self):
    keeper = self._keeper()
    keeper.prev_desire = np.ones(8, dtype=np.float32)
    self._check(keeper, keeper)


class TestSwapEvents(OpenpilotTestCase):
  def test_the_events_have_alerts(self):
    from openpilot.sunnypilot.selfdrive.selfdrived.events import EVENTS_SP
    for name in ('bigModelAvailable', 'bigModelLinkLost'):
      self.assertIn(getattr(custom.OnroadEventSP.EventName, name), EVENTS_SP)

  def test_the_tracker_runs_with_the_link_off(self):
    tracker = jetlink_adapter.swap_events(0.01)
    self.assertIsNotNone(tracker)
    flags = tracker.update(True, False, False)
    self.assertIsInstance(flags, Flags)
    self.assertFalse(any(flags))
    self.assertFalse(tracker.settling)


class TestRestartingProcess(unittest.TestCase):
  def _process(self):
    from openpilot.sunnypilot.jetlink_adapter.process import jetlinkd
    p = jetlinkd()
    self.assertEqual(p.name, jetlink_adapter.OWNER)
    p.clock = 100.0
    p.now = lambda: p.clock
    return p

  def test_a_quick_death_backs_off_and_a_long_run_does_not(self):
    p = self._process()
    started = []
    with mock.patch('openpilot.system.manager.process.PythonProcess.start', lambda self: started.append(self.clock)), \
         mock.patch.object(type(p), 'stop', lambda self, *a, **k: setattr(self, 'proc', None)):
      p.start()
      self.assertEqual(started, [100.0])
      p.proc = SimpleNamespace(exitcode=1)   # died 1 s after it started
      p.clock = 101.0
      p.start()
      self.assertEqual(started, [100.0], "a quick death starts again only after the backoff")
      self.assertEqual(p.backoff, p.BACKOFF)
      p.clock = 101.0 + p.BACKOFF
      p.start()
      self.assertEqual(started[-1], 101.0 + p.BACKOFF)
      p.proc = SimpleNamespace(exitcode=1)   # ran long this time
      p.clock += 60.0
      p.start()
      self.assertEqual(started[-1], p.clock)
      self.assertEqual(p.backoff, 0.0)


class TestHardwared(unittest.TestCase):
  def test_shutdown_waits_for_the_host_then_gives_up(self):
    from openpilot.sunnypilot.jetlink_adapter.hardwared import OFF_WAIT_S, JetlinkHardwared
    clock = [0.0]
    hw = JetlinkHardwared(now=lambda: clock[0])
    with mock.patch.object(jetlink_adapter, 'shutdown_step', return_value=False) as step:
      self.assertFalse(hw.shutdown_ready(False, None))
      self.assertFalse(hw.powering_off)
      self.assertFalse(hw.shutdown_ready(True, 1.0))
      self.assertTrue(hw.powering_off)
      clock[0] = OFF_WAIT_S - 1
      self.assertFalse(hw.shutdown_ready(False, 1.0), "once wanted, the power monitor is not asked again")
      clock[0] = OFF_WAIT_S
      self.assertTrue(hw.shutdown_ready(False, 1.0))
      self.assertTrue(all(call.args[0] for call in step.call_args_list[1:]))

  def test_shutdown_goes_ahead_when_jetlink_says_so(self):
    from openpilot.sunnypilot.jetlink_adapter.hardwared import JetlinkHardwared
    hw = JetlinkHardwared(now=lambda: 0.0)
    with mock.patch.object(jetlink_adapter, 'shutdown_step', return_value=True):
      self.assertTrue(hw.shutdown_ready(True, 1.0))

  def test_the_alert_is_only_for_a_link_that_cannot_run(self):
    from openpilot.sunnypilot.jetlink_adapter.hardwared import JetlinkHardwared
    seen = []
    for reason in (None, 'no gadget'):
      with mock.patch.object(jetlink_adapter, 'reason', return_value=reason):
        JetlinkHardwared().alerts(lambda key, show, extra_text=None: seen.append((key, show, extra_text)))
    self.assertEqual(seen, [('Offroad_JetlinkUnavailable', False, None), ('Offroad_JetlinkUnavailable', True, 'no gadget')])


if __name__ == '__main__':
  os.environ.setdefault('PYTHONPATH', str(ROOT))
  unittest.main()
