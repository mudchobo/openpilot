"""
Copyright (c) 2021-, Haibin Wen, sunnypilot, and a number of other contributors.

This file is part of sunnypilot and is licensed under the MIT License.
See the LICENSE.md file in the root directory for more details.
"""
from openpilot.selfdrive.ui.sunnypilot.layouts.settings.vehicle.brands.base import BrandSettings
from openpilot.selfdrive.ui.ui_state import ui_state
from openpilot.system.ui.lib.multilang import tr
from openpilot.system.ui.sunnypilot.widgets.list_view import multiple_button_item_sp, toggle_item_sp
from opendbc.car.hyundai.values import CAR, HyundaiFlags, UNSUPPORTED_LONGITUDINAL_CAR


class HyundaiSettings(BrandSettings):
  def __init__(self):
    super().__init__()
    self.alpha_long_available = False

    tuning_texts = [tr("Off"), tr("Dynamic"), tr("Predictive")]
    self.longitudinal_tuning_item = multiple_button_item_sp(tr("Custom Longitudinal Tuning"), "", tuning_texts,
                                                            button_width=300, callback=self._on_tuning_selected,
                                                            param="HyundaiLongitudinalTuning", inline=False)
    self.can_canfd_blended = False
    self.radar_tracks_toggle = toggle_item_sp(tr("Radar Tracks (Beta)"), "", param="HyundaiRadarTracks")
    self.navi_camera_toggle = toggle_item_sp(tr("Slow Down for Navigation Speed Cameras"), "", param="HyundaiNaviCameraSlowdown")
    self.items = [self.longitudinal_tuning_item, self.radar_tracks_toggle, self.navi_camera_toggle]

  @staticmethod
  def _on_tuning_selected(index):
    ui_state.params.put("HyundaiLongitudinalTuning", index)

  def update_settings(self):
    self.alpha_long_available = False
    self.can_canfd_blended = False
    bundle = ui_state.params.get("CarPlatformBundle")
    if bundle:
      platform = bundle.get("platform")
      self.alpha_long_available = CAR[platform] not in set().union(*UNSUPPORTED_LONGITUDINAL_CAR.values())
      self.can_canfd_blended = bool(CAR[platform].config.flags & HyundaiFlags.CAN_CANFD_BLENDED)
    elif ui_state.CP is not None:
      self.alpha_long_available = ui_state.CP.alphaLongitudinalAvailable
      self.can_canfd_blended = bool(ui_state.CP.flags & HyundaiFlags.CAN_CANFD_BLENDED)

    self._update_radar_tracks()
    self._update_navi_camera()

    tuning_param = int(ui_state.params.get("HyundaiLongitudinalTuning") or "0")
    long_enabled = ui_state.has_longitudinal_control

    long_tuning_descs = [
      tr("Your vehicle will use the Default longitudinal tuning."),
      tr("Your vehicle will use the Dynamic longitudinal tuning."),
      tr("Your vehicle will use the Predictive longitudinal tuning."),
    ]
    long_tuning_desc = long_tuning_descs[tuning_param] if tuning_param < len(long_tuning_descs) else long_tuning_descs[0]

    longitudinal_tuning_disabled = not ui_state.is_offroad() or not long_enabled
    if longitudinal_tuning_disabled:
      if not ui_state.is_offroad():
        long_tuning_desc = tr("This feature is unavailable while the car is onroad.")
      elif not long_enabled:
        long_tuning_desc = tr("This feature is unavailable because sunnypilot Longitudinal Control (Alpha) is not enabled.")

    self.longitudinal_tuning_item.action_item.set_enabled(not longitudinal_tuning_disabled)
    self.longitudinal_tuning_item.set_description(long_tuning_desc)
    self.longitudinal_tuning_item.show_description(True)
    self.longitudinal_tuning_item.action_item.set_selected_button(tuning_param)
    self.longitudinal_tuning_item.set_visible(self.alpha_long_available)

  def _update_radar_tracks(self):
    desc = tr("Use the front radar's object tracks (0x210-0x21F on A-CAN) for lead detection alongside the camera. " +
              "Only stationary and moving targets are used. This also turns on the radar-dependent longitudinal jerk limits. " +
              "Has no effect if the car does not send these tracks.")
    if not ui_state.is_offroad():
      desc = f"<b>{tr('This feature is unavailable while the car is onroad.')}</b><br><br>{desc}"
    self.radar_tracks_toggle.action_item.set_enabled(ui_state.is_offroad())
    self.radar_tracks_toggle.set_description(desc)
    self.radar_tracks_toggle.show_description(True)
    self.radar_tracks_toggle.set_visible(self.can_canfd_blended)

  def _update_navi_camera(self):
    desc = tr("Slow down to the limit of the speed camera the car's own navigation is warning about, then return to the set speed. " +
              "Press the gas pedal to override.")
    if not ui_state.has_longitudinal_control:
      desc = f"<b>{tr('This feature is unavailable because sunnypilot Longitudinal Control (Alpha) is not enabled.')}</b><br><br>{desc}"
    self.navi_camera_toggle.action_item.set_enabled(ui_state.has_longitudinal_control)
    self.navi_camera_toggle.set_description(desc)
    self.navi_camera_toggle.show_description(True)
    self.navi_camera_toggle.set_visible(self.can_canfd_blended)
