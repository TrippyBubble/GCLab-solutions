# dmgbuild layout of the GCLab disk image: a 660x400 window on the EnzyMed background, the app on the left and
# Applications on the right. Values come from tools/release-mac.sh through -D: app (path to GCLab.app),
# background (picture), applications (the Applications alias made by make-applications-alias.swift).
import os

app = defines["app"]
app_name = os.path.basename(app)

format = "UDZO"
filesystem = "HFS+"
# Applications is an alias with a smaller folder icon, so the app looks bigger than the folder. It is named with a
# no-break space: the arrows on the background already say what to do, so no caption is shown under the folder.
applications_name = "\u00a0"
files = [app, (defines["applications"], applications_name)]

background = defines["background"]
# The height leaves room for the title bar and Finder's bottom rows, or the bottom of the background is cut off.
window_rect = ((200, 120), (660, 490))
default_view = "icon-view"
show_status_bar = False
show_tab_view = False
show_toolbar = False
show_pathbar = False
show_sidebar = False

icon_size = 163  # the app; the folder is drawn at 130/163 of it
text_size = 13
arrange_by = None
# centres of the tiles on the background
icon_locations = {app_name: (165, 185), applications_name: (495, 185)}
