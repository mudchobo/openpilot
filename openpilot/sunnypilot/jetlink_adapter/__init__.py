"""
Jetlink on this fork: the adapter jetlink runs over, and the hooks manager,
modeld, modeld_v2, hardwared, selfdrived and the UI call.

Ported from zoompilot (Copyright (c) 2026-, Zeph Leggett, MIT License), whose
adapter this follows, cut down to jetlink's own defaults where zoompilot wires
in its own messages and model catalog: the big model is the one picked on the
Jetson, Mac or phone (else jetlink's default), and its state reaches selfdrived
through modeld's runtime record rather than a message field.

jetlink (the jetlink_repo submodule) runs comma's large driving model on an
attached Jetson, Mac or iPhone over the USB-C port. Its stock adapter
(jetlink.openpilot.stock) knows stock openpilot's paths; Adapter below is that
with this fork's MADS and modeld_v2. The hooks (jetlink.openpilot.hooks) never
raise, and answer as if the link were off when jetlink is not checked out or
speaks another API.

comma's chestnut board is not jetlink's business: modeld, hardwared and the UI
handle it natively, and jetlink keeps the link off while one is fitted.

manager imports this module to build the process list and runs it as jetlinkd,
the resident USB gadget owner, so the top level is the standard library only;
everything else is imported where it is used (tests hold the line).
"""
from __future__ import annotations

import functools
import os
import threading
from collections import namedtuple
from pathlib import Path

# the version of jetlink.openpilot's API this adapter is written to; any other
# is treated as jetlink being absent, with the reason as the offroad alert
API = 4

# the gadget owner, as manager names the process and selfdrived ignores it
OWNER = 'jetlinkd'

# the Jetlink setting, stored as an index: jetlink.openpilot.MODES, written out
# so the panels build the setting without a jetlink checkout. wifi (3) is set
# over SSH only, for testing, so the panels offer the rest
MODES = ('off', 'usb', 'ios', 'wifi')
PANEL_MODES = MODES[:3]
# the modes that hold the comma's USB port, as jetlink.openpilot.interface.PORT_MODES
PORT_MODES = ('usb', 'ios')

# the params jetlink reads and writes, all declared in params_keys.h: jetlink's
# canonical names (jetlink.openpilot.stock.Stock.KEYS). No big-model slot or
# catalog, so jetlink runs the model picked on the host, else its default
_Keys = namedtuple('_Keys', 'link offroad progress spec charge_phone fetch')
KEYS = _Keys(link='JetlinkLink', offroad='IsOffroad', progress='JetlinkProgress', spec='JetlinkSpec',
             charge_phone='JetlinkChargePhone', fetch='JetlinkFetch')

_AGNOS = os.path.isfile('/AGNOS')


def _params_dir() -> Path:
  """The params store's directory, by params.cc and hw.h's rule: PARAMS_ROOT,
  else /data/params on a device and $HOME/.comma<OPENPILOT_PREFIX>/params
  elsewhere, then /<OPENPILOT_PREFIX, or d>. Per call, so it follows a prefix
  as Params does; the environment only, so it never raises."""
  prefix = os.environ.get('OPENPILOT_PREFIX', '')
  root = os.environ.get('PARAMS_ROOT')
  if root is None:
    root = '/data/params' if _AGNOS else os.environ.get('HOME', '') + '/.comma' + prefix + '/params'
  return Path(root) / os.environ.get('OPENPILOT_PREFIX', 'd')


def _link_mode() -> str:
  """The Jetlink setting, one of MODES, read as a file, so it works with no
  jetlink at all. Unset or unreadable is 'off'."""
  try:
    index = int((_params_dir() / KEYS.link).read_bytes())
  except (OSError, ValueError):
    return 'off'
  return MODES[index] if 0 <= index < len(MODES) else 'off'


def link_mode() -> str:
  return _link_mode()


def link_on() -> bool:
  """Is the Jetlink setting on? So that a jetlink this build cannot use tells
  only someone who turned the link on."""
  return _link_mode() != 'off'


def link_holds_port() -> bool:
  """Does the Jetlink setting hold the comma's USB port? Over Wi-Fi it does not."""
  return _link_mode() in PORT_MODES


def chestnut_cable(connected: bool | None = None) -> bool:
  """A cable on the port, for modeld's and the UI's chestnut guess: `connected`,
  or the port read now. A Jetson or an iPhone on the port is a cable too, so it
  counts only while Jetlink holds no port, and a USB host (a PC) never is."""
  from openpilot.common.hardware.usb import cable_connected, usb_host_connected
  if connected is None:
    connected = cable_connected()
  return connected and not link_holds_port() and not usb_host_connected()


def _action_with_blendful(get_action_from_model, min_lat_control_speed: float):
  """Stock modeld's action function taking Blendful's callback as modeld_v2's
  ModelState.get_action_from_model does, for a large model joined in modeld_v2.
  Stock leaves the curvature unsmoothed (LAT_SMOOTH_SECONDS 0), so adding the
  correction to its answer is adding it before the smoothing."""
  def action(model_output, prev_action, lat_action_t, long_action_t, v_ego, blendful=None):
    result = get_action_from_model(model_output, prev_action, lat_action_t, long_action_t, v_ego)
    if blendful is not None:
      correction = blendful(result.desiredCurvature)
      if v_ego > min_lat_control_speed:
        result.desiredCurvature += correction
    return result
  return action


@functools.cache
def _adapter_class():
  from jetlink.openpilot.interface import Keys
  from jetlink.openpilot.stock import Stock

  class Adapter(Stock):
    """jetlink.openpilot.interface.Openpilot over this fork: stock openpilot
    but for what follows."""
    KEYS = Keys(**KEYS._asdict())
    # MADS's state rides on carControlSP
    IN_CONTROL_SERVICES = ('carState', 'carControl', 'carControlSP')

    def chestnut_present(self) -> bool:
      # modeld's own test, the one it runs the big model on: a chestnut whose firmware names itself
      from openpilot.selfdrive.modeld.helpers import chestnut_present
      return chestnut_present()

    def small_reset(self, small):
      # stock modeld, and modeld_v2's native bundles (NativeTinygradAdapter), swap each
      # recurrent state with its next_ output every frame (openpilot #39534), so the state
      # the next frame reads is either buffer of the pair: zero both. jetlink's own reset
      # (warp.reset_for_stock) zeroes only the input half, which after an odd number of
      # frames is the one the model writes, leaving a stale history for the hand-back
      keeper = getattr(small, 'adapter', None)
      if keeper is None or not getattr(keeper, 'is_native', False):
        keeper = small
      names = ('input_queues', 'state_pairs', 'packed_input', 'outputs')
      if not all(hasattr(keeper, name) for name in names):
        return super().small_reset(small)   # another layout: jetlink's own reset
      from jetlink.openpilot.warp import reset_queues
      queues = [q for name, next_name in keeper.state_pairs.items()
                for q in (keeper.input_queues[name], keeper.outputs[next_name])]
      return reset_queues(queues, (keeper.packed_input,), getattr(small, 'prev_desire', None))

    def model_constants(self):
      # modeld_v2 reads its constants off the model, a superset of stock modeld's
      from openpilot.sunnypilot.modeld_v2.constants import ModelConstants
      return ModelConstants

    def action_function(self):
      # modeld_v2 passes Blendful's correction as a callback on the raw curvature
      from openpilot.selfdrive.modeld.modeld import MIN_LAT_CONTROL_SPEED, get_action_from_model
      return _action_with_blendful(get_action_from_model, MIN_LAT_CONTROL_SPEED)

    def engaged(self, sm) -> bool:
      # selfdrived's enabled or MADS's, as controlsd republishes them. MADS counts
      # with its lateral paused (a stop, a blinker, the brake): it steers again on its own
      return bool(sm['carControl'].enabled or sm['carControlSP'].mads.enabled)

    def camera_clients(self):
      # jetlink's own VisionIPC clients for the cameras the model reads, (main, extra) as
      # modeld pairs them: it warps a frame as soon as the rows its crop reads are in the
      # buffer, before camerad publishes it (jetlink.openpilot.ahead). JETLINK_AHEAD=0 turns it off
      import time
      from msgq.visionipc import VisionIpcClient
      from openpilot.cereal.visionipc import VisionStreamType
      available = VisionIpcClient.available_streams('camerad', False)
      if not available:
        return None
      kinds = [VisionStreamType.VISION_STREAM_WIDE_ROAD]
      if VisionStreamType.VISION_STREAM_NARROW_ROAD in available:
        kinds.insert(0, VisionStreamType.VISION_STREAM_NARROW_ROAD)
      clients = [VisionIpcClient('camerad', kind, True) for kind in kinds]
      end = time.monotonic() + 5.0
      for client in clients:
        while not client.connect(False):
          if time.monotonic() > end:
            return None
          time.sleep(0.05)
      return clients[0], clients[-1]

  return Adapter


def adapter():
  """The adapter, for jetlink's entry points that run as their own process."""
  return _adapter_class()()


def owner_config():
  """What jetlinkd needs: data only, so the owner imports nothing heavy."""
  return _adapter_class().owner_config()


def main() -> None:
  """jetlinkd: hold the USB gadget until manager stops this process."""
  _adapter_class().main()


# -- the hooks ----------------------------------------------------------------

# this process's hooks, made on first use and kept, the link off included:
# Python does not cache a failed import. One per process, so that prepare() and
# attach() reach the same jetlink
_hooks = None
_making = threading.Lock()


def hooks():
  """jetlink.openpilot.hooks.Hooks over this adapter, or the link off."""
  global _hooks
  with _making:
    if _hooks is None:
      _hooks = _guard()
    return _hooks


def _guard():
  # inside a function, so a jetlink that fails to import lands here too
  try:
    import jetlink
    if getattr(jetlink, '__file__', None) is None:
      return _Off()   # an empty jetlink_repo, which Python takes for a namespace package
    from jetlink.openpilot.hooks import Hooks
  except ModuleNotFoundError as e:
    if e.name == 'jetlink':
      return _Off()   # no checkout: the link does not exist on this device
    if (e.name or '').startswith('jetlink.'):
      return _unusable("jetlink package too old for this build", e)
    return _unusable(f"jetlink failed to load: {e}", e)
  except Exception as e:
    return _unusable(f"jetlink failed to load: {type(e).__name__}: {e}", e)
  try:
    return Hooks(API, adapter, link_on=link_on, log=_cloudlog)
  except Exception as e:
    return _unusable(str(e), e)   # another API, which it names


def _cloudlog():
  from openpilot.common.swaglog import cloudlog
  return cloudlog


def _unusable(why: str, error: Exception) -> _Off:
  try:
    _cloudlog().error("jetlink: %s", why, exc_info=error)
  except Exception:
    pass
  return _Off(why)


class _Off:
  """Every hook with the link off; reason() says why, to someone who turned the
  link on. The fork's own: jetlink's Off cannot answer for a jetlink that is
  missing or too old to have it. A wanted power-off goes ahead: no jetlink must
  keep a comma on to drain the car's battery."""
  ANSWERS = {'should_run': False, 'status': None, 'prepare': False, 'attach': lambda model, *_: model,
             'handed_over': False, 'state': 'none', 'runtime': None, 'shutdown_step': lambda wanted, reason='': wanted,
             'swap_events': None}

  def __init__(self, why: str = ''):
    self.why = why

  def reason(self) -> str | None:
    return self.why if self.why and link_on() else None

  def __getattr__(self, name: str):
    if name not in self.ANSWERS:
      raise AttributeError(name)
    answer = self.ANSWERS[name]
    return answer if callable(answer) else lambda *args: answer


def _hook(name: str):
  def call(*args):
    return getattr(hooks(), name)(*args)
  call.__name__ = call.__qualname__ = name
  return call


# the hooks by the names the hook lines call, each this process's hooks() at the
# call: jetlink.openpilot.hooks says what each does and answers
HOOK_NAMES = (*_Off.ANSWERS, 'reason')
(should_run, status, prepare, attach, handed_over, state, runtime, shutdown_step, swap_events,
 reason) = map(_hook, HOOK_NAMES)
