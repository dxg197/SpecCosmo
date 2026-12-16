#!/bin/bash
# Sign, package, notarize and staple SpecCosmo.app (built by packaging/make_macos_app.py).
#
#   packaging/sign_macos.sh app   [dist]   sign every Mach-O (hardened runtime + timestamp), then the bundle
#   packaging/sign_macos.sh dmg   [dist]   build SpecCosmo-<version>-macOS.dmg from the signed app and sign it
#   packaging/sign_macos.sh notarize [dist] submit the dmg to Apple, wait, staple the ticket
#   packaging/sign_macos.sh verify [dist]  codesign --verify on the app, spctl on app and dmg
#   packaging/sign_macos.sh all   [dist]   app + dmg + notarize + verify
#
# Identity: the SHA-1 of the Developer ID Application certificate (two certificates share the name,
# so a name is ambiguous). Notary credentials come from a keychain profile; this script never sees a
# password. Run it in your own Terminal: codesign may ask to use the signing key.
set -euo pipefail
ID="${SPECCOSMO_SIGN_ID:-EDDF28A73A4DFA68D0B49D2DD1FAB741A34777F2}"
PROFILE="${SPECCOSMO_NOTARY_PROFILE:-ggqc-notary}"
DIST="${2:-$(cd "$(dirname "$0")/.." && pwd)/dist}"
APP="$DIST/SpecCosmo.app"
[ -d "$APP" ] || { echo "ABORT: $APP missing -- run packaging/make_macos_app.py first" >&2; exit 1; }
VER="$(/usr/libexec/PlistBuddy -c 'Print :CFBundleShortVersionString' "$APP/Contents/Info.plist")"
DMG="$DIST/SpecCosmo-$VER-macOS.dmg"

machos() {   # every Mach-O in the bundle, deepest paths first (sign inside-out)
  find "$APP" -type f -print0 | while IFS= read -r -d '' f; do
    case "$(file -b "$f")" in *Mach-O*) printf '%s\n' "$f";; esac
  done | awk '{ print length($0) "\t" $0 }' | sort -rn | cut -f2-
}

sign_app() {
  find "$APP" \( -name '.DS_Store' -o -name '._*' \) -delete
  xattr -cr "$APP"
  n=0
  while IFS= read -r f; do
    codesign --force --options runtime --timestamp --sign "$ID" "$f"; n=$((n+1))
  done < <(machos)
  echo ">>> signed $n Mach-O files"
  [ "$n" -ge 100 ] || { echo "ABORT: only $n Mach-O files signed -- expected the full runtime" >&2; exit 1; }
  codesign --force --options runtime --timestamp --sign "$ID" "$APP"
  codesign --verify --deep --strict --verbose=1 "$APP"
}

make_dmg() {
  stage="$(mktemp -d)"
  cp -R "$APP" "$stage/"
  ln -s /Applications "$stage/Applications"
  rm -f "$DMG"
  hdiutil create -quiet -volname "SpecCosmo $VER" -srcfolder "$stage" -fs HFS+ -format UDZO -ov "$DMG"
  rm -rf "$stage"
  codesign --force --timestamp --sign "$ID" "$DMG"
  ls -lh "$DMG"
}

notarize() {
  xcrun notarytool submit "$DMG" --keychain-profile "$PROFILE" --wait
  xcrun stapler staple "$DMG"
  xcrun stapler validate "$DMG"
}

verify() {
  codesign --verify --deep --strict "$APP" && echo ">>> app signature OK"
  # the signed app must still start: library validation rejects code from outside the bundle
  for a in arm64 x86_64; do
    SPECCOSMO_ARCH=$a arch -$a "$APP/Contents/MacOS/SpecCosmo" --selftest || { echo "ABORT: signed app fails its selftest ($a)" >&2; exit 1; }
  done
  spctl --assess --type execute -v "$APP" || true
  [ -f "$DMG" ] && spctl --assess --type open --context context:primary-signature -v "$DMG" || true
}

case "${1:-}" in
  app) sign_app ;;
  dmg) make_dmg ;;
  notarize) notarize ;;
  verify) verify ;;
  all) sign_app; make_dmg; notarize; verify ;;
  *) sed -n 2,13p "$0"; exit 2 ;;
esac
