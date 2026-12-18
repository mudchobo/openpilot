"""
The Jetlink setting and its status line, shared by the tici and mici models
panels. The setting is an index into jetlink_adapter.MODES: Off, USB (a Jetson,
a Linux PC, a Mac or an Android phone) or iOS (an iPhone or iPad); Wi-Fi (3)
is set over SSH only, for testing. Changed offroad only: jetlinkd and modeld
read it as they start.
"""
import time

from openpilot.selfdrive.ui.ui_state import ui_state
from openpilot.sunnypilot import jetlink_adapter
from openpilot.sunnypilot.jetlink_adapter import KEYS, MODES, PANEL_MODES
from openpilot.system.ui.lib.multilang import tr

MODE_TITLES = {"off": "Off", "usb": "USB", "ios": "iOS", "wifi": "Wi-Fi"}

# jetlink.openpilot.status.PHASES, as the panels say them; one this list does not
# know (PHASES only grows) shows as is
PHASE_TEXT = {
  "unavailable": "Unavailable",
  "off": "Off",
  "active": "Big model driving",
  "waiting": "Ready, re-engage to switch",
  "reconnecting": "Reconnecting",
  "failed": "Failed",
  "preparing": "Preparing the model",
  "connecting": "Connecting",
  "prepared": "Ready",
}

DESCRIPTION = ("Runs comma's large driving model on a computer or phone connected to the comma's USB-C port with a USB 3 cable. " +
               "USB: a Jetson, a Mac, a Linux PC or an Android phone. iOS: an iPhone or iPad. Power the comma from the car harness, " +
               "never from that port, and the host from its own supply. ADB is off while Jetlink is on. Experimental: if the link drops " +
               "while engaged, the small model drives on.")

STATUS_PERIOD_S = 0.5


def link_mode() -> str:
  """The setting as stored, one of MODES."""
  index = ui_state.params.get(KEYS.link, return_default=True)
  return MODES[index] if isinstance(index, int) and 0 <= index < len(MODES) else "off"


def set_link_mode(index: int) -> None:
  if 0 <= index < len(PANEL_MODES):
    ui_state.params.put(KEYS.link, index)


class StatusLine:
  """jetlink's status snapshot, read at most twice a second, as one line of text."""
  def __init__(self):
    self._next = 0.0
    self._text = ""

  def text(self) -> str:
    now = time.monotonic()
    if now >= self._next:
      self._next = now + STATUS_PERIOD_S
      self._text = self._read()
    return self._text

  @staticmethod
  def _read() -> str:
    status = jetlink_adapter.status()
    mode = link_mode()
    if status is None:
      return tr("Jetlink is not available on this build.") if mode != "off" else ""
    if not status.shown:
      return ""
    parts = [tr(PHASE_TEXT.get(status.phase, status.phase))]
    if status.reason:
      parts.append(status.reason)
    msg = (status.progress or {}).get("msg")
    if msg and status.phase in ("preparing", "connecting", "failed"):
      parts.append(str(msg))
    port = status.port_state
    if port == "connected":
      parts.append(f"{tr('Connected:')} {status.transport}")
    elif port == "empty":
      parts.append(tr("Nothing on the USB port"))
    elif port == "device":
      parts.append(tr("A device is on the USB port"))
    model = status.active_model or status.model
    if model:
      parts.append(f"{tr('Model:')} {model}")
    return " · ".join(parts)
